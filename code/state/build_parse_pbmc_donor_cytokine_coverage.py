#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import os
import shutil
import time
from pathlib import Path

import h5py
import numpy as np

DEFAULT_SOURCE_ORDER = "Donor3,Donor7,Donor2,Donor6,Donor1,Donor4,Donor5,Donor8"
DEFAULT_TEST_DONORS = "Donor9,Donor10,Donor11,Donor12"
DEFAULT_K_LIST = "1,2,4,8"
DEFAULT_OBS_COLUMNS = "all"


def log(msg: str) -> None:
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}", flush=True)


def csv_list(value: str) -> list[str]:
    return [x.strip() for x in value.split(',') if x.strip()]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=(
            "Build Parse-PBMC global donor-cytokine coverage views for State ST+HVG. "
            "Each k view contains k source donors plus fixed test donors; test donor PBS is visible, "
            "test donor cytokine-treated cells are zeroshot test."
        )
    )
    p.add_argument('--input-h5ad', default='/data/zyfeng/State/Parse_PBMC/data/processed_data/train_data.h5ad')
    p.add_argument('--dataset-root', default='/data/zyfeng/State/Parse_PBMC/data/donor_cytokine_coverage/global')
    p.add_argument('--split-root', default='/data/zyfeng/State/splits/parse_pbmc_donor_cytokine_coverage/global')
    p.add_argument('--env-root', default='/data/zyfeng/State/Script/env_files/Parse_PBMC_donor_cytokine_coverage/global')
    p.add_argument('--dataset-prefix', default='parse_pbmc_donor_cytokine_coverage')
    p.add_argument('--source-donor-order', default=DEFAULT_SOURCE_ORDER)
    p.add_argument('--test-donors', default=DEFAULT_TEST_DONORS)
    p.add_argument('--k-list', default=DEFAULT_K_LIST)
    p.add_argument('--seed', type=int, default=42)
    p.add_argument('--donor-col', default='donor')
    p.add_argument('--pert-col', default='cytokine')
    p.add_argument('--cell-type-col', default='cell_type')
    p.add_argument('--control-pert', default='PBS')
    p.add_argument('--obs-columns', default=DEFAULT_OBS_COLUMNS, help="Comma-separated obs columns to keep, or 'all'.")
    p.add_argument('--row-chunk', type=int, default=20000)
    p.add_argument(
        '--hardlink-full-view',
        action='store_true',
        default=True,
        help='If a k view keeps all rows, create a hard link to input h5ad instead of copying 74G again.',
    )
    p.add_argument('--overwrite', action='store_true')
    p.add_argument('--make-envs', action='store_true', help='Also write State env files and run_all.sh.')
    return p.parse_args()


def copy_attrs(src, dst) -> None:
    for key, value in src.attrs.items():
        dst.attrs[key] = value


def decode_array(ds: h5py.Dataset) -> np.ndarray:
    if ds.dtype.kind == 'O':
        return ds.asstr()[:]
    return ds[:]


def read_obs_column(obs: h5py.Group, col: str) -> np.ndarray:
    obj = obs[col]
    if isinstance(obj, h5py.Dataset):
        arr = decode_array(obj)
        return arr.astype(str)
    if isinstance(obj, h5py.Group):
        codes = obj['codes'][:]
        cats = obj['categories'].asstr()[:]
        return cats[codes].astype(str)
    raise TypeError(f'Unsupported obs column: {col}')




def read_obs_codes(obs: h5py.Group, col: str) -> tuple[np.ndarray, list[str], dict[str, int]]:
    """Read obs column as integer codes plus categories without expanding to strings.

    Parse-PBMC donor/cytokine columns are categorical, so this avoids allocating
    a 9.7M-length string array.  For non-categorical columns, fall back to
    unique-value coding.
    """
    obj = obs[col]
    if isinstance(obj, h5py.Group):
        codes = obj['codes'][:].astype(np.int64, copy=False)
        categories = [str(x) for x in obj['categories'].asstr()[:]]
        code_by_value = {v: i for i, v in enumerate(categories)}
        return codes, categories, code_by_value
    if isinstance(obj, h5py.Dataset):
        values = decode_array(obj).astype(str)
        categories_arr, codes = np.unique(values, return_inverse=True)
        categories = [str(x) for x in categories_arr]
        code_by_value = {v: i for i, v in enumerate(categories)}
        return codes.astype(np.int64, copy=False), categories, code_by_value
    raise TypeError(f'Unsupported obs column: {col}')


def codes_for(values: list[str], code_by_value: dict[str, int], label: str) -> np.ndarray:
    missing = [v for v in values if v not in code_by_value]
    if missing:
        raise KeyError(f'Missing {label}: {missing}')
    return np.array([code_by_value[v] for v in values], dtype=np.int64)


def copy_dataset_rows(src_ds: h5py.Dataset, dst_group: h5py.Group, name: str, row_idx: np.ndarray, chunk_rows: int = 500000) -> h5py.Dataset:
    n = row_idx.shape[0]
    if src_ds.dtype.kind == 'O':
        ds = dst_group.create_dataset(name, shape=(n,), dtype=h5py.string_dtype('utf-8'))
        for out_start in range(0, n, chunk_rows):
            out_end = min(out_start + chunk_rows, n)
            ds[out_start:out_end] = src_ds.asstr()[row_idx[out_start:out_end]].astype(object)
    else:
        ds = dst_group.create_dataset(name, shape=(n,), dtype=src_ds.dtype, chunks=(min(chunk_rows, n),))
        for out_start in range(0, n, chunk_rows):
            out_end = min(out_start + chunk_rows, n)
            ds[out_start:out_end] = src_ds[row_idx[out_start:out_end]]
    copy_attrs(src_ds, ds)
    return ds


def copy_obs_subset(src_obs: h5py.Group, dst: h5py.File, row_idx: np.ndarray, keep_columns: set[str] | None) -> None:
    out = dst.create_group('obs')
    copy_attrs(src_obs, out)
    index_key = src_obs.attrs.get('_index', '_index')
    n = row_idx.shape[0]
    log(f'write obs index n={n:,}')
    idx = out.create_dataset(index_key, shape=(n,), dtype=np.int64, chunks=(min(1_000_000, n),))
    for start in range(0, n, 1_000_000):
        end = min(start + 1_000_000, n)
        idx[start:end] = np.arange(start, end, dtype=np.int64)
    idx.attrs['encoding-type'] = 'array'
    idx.attrs['encoding-version'] = '0.2.0'

    original_order = list(src_obs.attrs.get('column-order', []))
    if keep_columns is None:
        selected_order = [c for c in original_order if c in src_obs and c != index_key]
    else:
        missing = sorted(keep_columns.difference(src_obs.keys()))
        if missing:
            raise KeyError(f'Missing requested obs columns: {missing}')
        selected_order = [c for c in original_order if c in keep_columns]

    for col in selected_order:
        obj = src_obs[col]
        log(f'copy obs/{col}')
        if isinstance(obj, h5py.Dataset):
            copy_dataset_rows(obj, out, col, row_idx)
        elif isinstance(obj, h5py.Group):
            sub = out.create_group(col)
            copy_attrs(obj, sub)
            # categories stay unchanged; codes subset by rows.
            obj.copy('categories', sub)
            copy_dataset_rows(obj['codes'], sub, 'codes', row_idx)
        else:
            raise TypeError(f'Unsupported obs object: {col}')
    out.attrs['column-order'] = np.array(selected_order, dtype=object)


def copy_dense_x_subset(src_x: h5py.Dataset, dst: h5py.File, row_idx: np.ndarray, row_chunk: int) -> None:
    n = row_idx.shape[0]
    n_vars = src_x.shape[1]
    log(f'copy X rows={n:,}, vars={n_vars:,}')
    x = dst.create_dataset('X', shape=(n, n_vars), dtype=src_x.dtype, chunks=(min(row_chunk, n), n_vars), compression=None)
    x.attrs['encoding-type'] = 'array'
    x.attrs['encoding-version'] = '0.2.0'
    t0 = time.time()
    for out_start in range(0, n, row_chunk):
        out_end = min(out_start + row_chunk, n)
        x[out_start:out_end, :] = src_x[row_idx[out_start:out_end], :]
        if out_start == 0 or out_end == n or (out_start // row_chunk) % 25 == 0:
            elapsed = max(time.time() - t0, 1e-6)
            log(f'copy X {out_end:,}/{n:,} ({out_end / n:.1%}), {out_end / elapsed:,.0f} rows/s')


def copy_group_if_exists(src: h5py.File, dst: h5py.File, name: str) -> None:
    if name in src:
        src.copy(name, dst)
    else:
        g = dst.create_group(name)
        g.attrs['encoding-type'] = 'dict'
        g.attrs['encoding-version'] = '0.1.0'


def write_toml(path: Path, dataset_name: str, dataset_dir: Path, test_donors: list[str]) -> None:
    lines = [
        '[datasets]',
        f'{dataset_name} = "{dataset_dir}"',
        '',
        '[training]',
        f'{dataset_name} = "train"',
        '',
        '[zeroshot]',
    ]
    for donor in test_donors:
        lines.append(f'"{dataset_name}.{donor}" = "test"')
    lines += ['', '[fewshot]', '']
    path.write_text('\n'.join(lines))


def write_env(path: Path, dataset_name: str, k: int, dataset_dir: Path, toml_path: Path, source_donors: list[str], test_donors: list[str], args: argparse.Namespace) -> None:
    context_label = f'k{k}_test4donors'
    run_tag = f'global_k{k}_seed{args.seed}_st_hvg'
    text = f'''PROJECT_ROOT="/data/zyfeng/State"
MODEL="state"
MODEL_CONFIG_NAME="state"
DATASET="{dataset_name}"
PROTOCOL="zeroshot"
SEED="{args.seed}"
RUN_TAG="{run_tag}"

RAW_ADATA_PATH="{dataset_dir}/train_data.h5ad"
METADATA_PATH="${{RAW_ADATA_PATH}}"
STATE_DATASET_DIR="{dataset_dir}"

CONTEXT_COL="{args.donor_col}"
PERT_COL="{args.pert_col}"
CONTROL_PERT="{args.control_pert}"
BATCH_COL="{args.cell_type_col}"
MIN_CELLS_PER_COMBO="20"

TARGET_CONTEXT="{','.join(test_donors)}"
VAL_CONTEXTS=""

CONDA_ENV="state_env"
WANDB_MODE="disabled"
NUMBA_CACHE_DIR="${{PROJECT_ROOT}}/tmp/numba_cache"
MPLCONFIGDIR="${{PROJECT_ROOT}}/tmp/matplotlib_cache"

NUM_HVGS="2000"
EMBED_KEY="X_hvg"
OUTPUT_SPACE="gene"
DATA_NUM_WORKERS="16"
TRAIN_MAX_STEPS="80000"
TRAIN_CKPT_EVERY_N_STEPS="2000"
TRAIN_BATCH_SIZE="32"
TRAIN_LR="3e-4"
CELL_SET_LEN="512"
MODEL_HIDDEN_DIM="768"
MODEL_BATCH_ENCODER="true"
STATE_TRAIN_EXTRA_ARGS="training.val_freq=1000 model.kwargs.n_encoder_layers=4 model.kwargs.n_decoder_layers=4 model.kwargs.transformer_backbone_key=llama model.kwargs.transformer_backbone_kwargs.num_attention_heads=12"
PREDICT_CHECKPOINT="best.ckpt"

# This experiment uses a prebuilt k-specific h5ad and TOML. Do not rebuild generic split.
RUN_SPLIT_BUILD="0"
RUN_SPLIT_VALIDATE="0"
RUN_PREPROCESS="0"
RUN_TRAIN="1"
RUN_PREDICT="1"

# Pipeline_use_env normally computes STATE_TOML_PATH from split paths. This run_all.sh calls State directly.
COVERAGE_K="{k}"
SOURCE_DONORS="{','.join(source_donors)}"
TEST_DONORS="{','.join(test_donors)}"
STATE_TOML_PATH="{toml_path}"
'''
    path.write_text(text)


def write_run_all(path: Path, env_paths: list[Path]) -> None:
    items = ' '.join(str(p) for p in env_paths)
    text = f'''#!/usr/bin/env bash
set -euo pipefail

ENV_FILES=(
'''
    for p in env_paths:
        text += f'  "{p}"\n'
    text += ''')

for env_file in "${ENV_FILES[@]}"; do
  echo "[$(date '+%F %T')] Running ${env_file}"
  # shellcheck disable=SC1090
  source "${env_file}"
  RUN_DIR="${PROJECT_ROOT}/results/${MODEL}/${DATASET}/donor_cytokine_coverage/k${COVERAGE_K}/seed_${SEED}/${RUN_TAG}"
  TRAIN_OUTPUT_DIR="${RUN_DIR}/${RUN_TAG}"
  mkdir -p "${RUN_DIR}"
  cat > "${RUN_DIR}/run_metadata.json" <<JSON
{
  "model": "${MODEL}",
  "dataset": "${DATASET}",
  "protocol": "donor_cytokine_coverage_global",
  "coverage_k": "${COVERAGE_K}",
  "seed": "${SEED}",
  "source_donors": "${SOURCE_DONORS}",
  "test_donors": "${TEST_DONORS}",
  "toml_path": "${STATE_TOML_PATH}",
  "dataset_dir": "${STATE_DATASET_DIR}",
  "train_output_dir": "${TRAIN_OUTPUT_DIR}"
}
JSON

  conda run -n "${CONDA_ENV}" python -m state tx train \
    data.kwargs.toml_config_path="${STATE_TOML_PATH}" \
    data.kwargs.num_workers="${DATA_NUM_WORKERS}" \
    data.kwargs.embed_key="${EMBED_KEY}" \
    data.kwargs.output_space="${OUTPUT_SPACE}" \
    data.kwargs.batch_col="${BATCH_COL}" \
    data.kwargs.pert_col="${PERT_COL}" \
    data.kwargs.cell_type_key="${CONTEXT_COL}" \
    data.kwargs.control_pert="${CONTROL_PERT}" \
    training.max_steps="${TRAIN_MAX_STEPS}" \
    training.ckpt_every_n_steps="${TRAIN_CKPT_EVERY_N_STEPS}" \
    training.batch_size="${TRAIN_BATCH_SIZE}" \
    training.lr="${TRAIN_LR}" \
    model.kwargs.cell_set_len="${CELL_SET_LEN}" \
    model.kwargs.hidden_dim="${MODEL_HIDDEN_DIM}" \
    model.kwargs.batch_encoder="${MODEL_BATCH_ENCODER}" \
    model="${MODEL_CONFIG_NAME}" \
    ${STATE_TRAIN_EXTRA_ARGS} \
    output_dir="${RUN_DIR}" \
    name="${RUN_TAG}"

  checkpoint="${PREDICT_CHECKPOINT}"
  if [[ "${checkpoint}" == "best.ckpt" && ! -f "${TRAIN_OUTPUT_DIR}/checkpoints/best.ckpt" ]]; then
    checkpoint="final.ckpt"
  fi
  conda run -n "${CONDA_ENV}" python -m state tx predict \
    --output-dir "${TRAIN_OUTPUT_DIR}" \
    --checkpoint "${checkpoint}" \
    --toml "${STATE_TOML_PATH}"
done
'''
    path.write_text(text)
    path.chmod(0o755)


def summarize_counts(
    donor_codes: np.ndarray,
    pert_codes: np.ndarray,
    donor_code_by_value: dict[str, int],
    pert_code_by_value: dict[str, int],
    control: str,
    source_donors: list[str],
    test_donors: list[str],
    row_idx: np.ndarray,
) -> dict:
    donor_sub = donor_codes[row_idx]
    pert_sub = pert_codes[row_idx]
    control_code = pert_code_by_value[control]
    donor_counts = {}
    control_counts = {}
    treated_counts = {}
    for donor in source_donors + test_donors:
        code = donor_code_by_value[donor]
        donor_mask = donor_sub == code
        donor_counts[donor] = int(donor_mask.sum())
        control_counts[donor] = int((donor_mask & (pert_sub == control_code)).sum())
        treated_counts[donor] = int((donor_mask & (pert_sub != control_code)).sum())
    return {
        'n_cells_total': int(row_idx.shape[0]),
        'n_cells_by_donor': donor_counts,
        'n_control_by_donor': control_counts,
        'n_treated_by_donor': treated_counts,
        'n_unique_cytokines': int(np.unique(pert_sub[pert_sub != control_code]).shape[0]),
    }


def main() -> None:
    log('entered build_parse_pbmc_donor_cytokine_coverage.py')
    args = parse_args()
    input_path = Path(args.input_h5ad)
    dataset_root = Path(args.dataset_root) / f'seed_{args.seed}'
    split_root = Path(args.split_root) / f'seed_{args.seed}'
    env_root = Path(args.env_root) / f'seed_{args.seed}'
    if not input_path.exists():
        raise FileNotFoundError(input_path)

    source_order = csv_list(args.source_donor_order)
    test_donors = csv_list(args.test_donors)
    k_list = [int(x) for x in csv_list(args.k_list)]
    if any(k > len(source_order) for k in k_list):
        raise ValueError('k cannot exceed number of source donors')
    if set(source_order) & set(test_donors):
        raise ValueError('source donors and test donors overlap')
    if args.obs_columns.strip().lower() == 'all':
        obs_columns = None
    else:
        obs_columns = set(csv_list(args.obs_columns))
        obs_columns.update([args.donor_col, args.pert_col, args.cell_type_col])

    env_paths: list[Path] = []
    log(f'opening input h5ad: {input_path}')
    with h5py.File(input_path, 'r') as src:
        log('opened input h5ad')
        log(f'root keys: {list(src.keys())}')
        donor_codes, donor_categories, donor_code_by_value = read_obs_codes(src['obs'], args.donor_col)
        log(f'read donor codes: n={donor_codes.shape[0]:,}, categories={donor_categories}')
        pert_codes, pert_categories, pert_code_by_value = read_obs_codes(src['obs'], args.pert_col)
        log(f'read perturbation codes: n={pert_codes.shape[0]:,}, n_categories={len(pert_categories)}')
        missing = sorted((set(source_order) | set(test_donors)).difference(donor_code_by_value))
        if missing:
            raise KeyError(f'Missing donors in h5ad: {missing}')
        if args.control_pert not in pert_code_by_value:
            raise KeyError(f'Missing control perturbation in h5ad: {args.control_pert}')
        if 'X' not in src or not isinstance(src['X'], h5py.Dataset):
            raise TypeError('Input h5ad must be HVG-only dense .X dataset')

        for k in k_list:
            source_donors = source_order[:k]
            keep_donor_codes = codes_for(source_donors + test_donors, donor_code_by_value, 'donors')
            row_idx = np.flatnonzero(np.isin(donor_codes, keep_donor_codes))
            dataset_name = f'{args.dataset_prefix}_global_k{k}'
            dataset_dir = dataset_root / f'k{k}'
            split_dir = split_root / f'k{k}'
            env_dir = env_root / f'k{k}'
            out_h5ad = dataset_dir / 'train_data.h5ad'
            toml_path = split_dir / f'{dataset_name}_seed{args.seed}.toml'
            manifest_path = split_dir / f'{dataset_name}_seed{args.seed}_manifest.json'
            summary_path = split_dir / f'{dataset_name}_seed{args.seed}_summary.json'

            if out_h5ad.exists() and not args.overwrite:
                raise FileExistsError(f'Output exists: {out_h5ad}; use --overwrite')
            for p in [dataset_dir, split_dir, env_dir]:
                p.mkdir(parents=True, exist_ok=True)
            partial = out_h5ad.with_suffix(out_h5ad.suffix + '.partial')
            if partial.exists():
                partial.unlink()
            if out_h5ad.exists() and args.overwrite:
                out_h5ad.unlink()

            log(f'k={k}: source={source_donors}, test={test_donors}, rows={row_idx.shape[0]:,}')
            if args.hardlink_full_view and row_idx.shape[0] == src['X'].shape[0] and np.array_equal(row_idx, np.arange(src['X'].shape[0])):
                log(f'k={k}: full-row view detected; creating hard link to input h5ad')
                os.link(input_path, out_h5ad)
            else:
                with h5py.File(partial, 'w') as dst:
                    copy_attrs(src, dst)
                    dst.attrs['encoding-type'] = 'anndata'
                    dst.attrs['encoding-version'] = '0.1.0'
                    copy_obs_subset(src['obs'], dst, row_idx, obs_columns)
                    src.copy('var', dst)
                    src.copy('uns', dst)
                    copy_dense_x_subset(src['X'], dst, row_idx, args.row_chunk)
                    # Keep X_hvg as hard link to X for State embed_key compatibility.
                    obsm = dst.create_group('obsm')
                    obsm.attrs['encoding-type'] = 'dict'
                    obsm.attrs['encoding-version'] = '0.1.0'
                    obsm['X_hvg'] = dst['X']
                    for name in ['layers', 'obsp', 'varm', 'varp']:
                        copy_group_if_exists(src, dst, name)
                    dst.attrs['donor_cytokine_coverage_summary_json'] = json.dumps({
                        'k': k,
                        'source_donors': source_donors,
                        'test_donors': test_donors,
                        'control_pert': args.control_pert,
                        'design': 'global_donor_coverage_natural_cell_count',
                    })
                partial.rename(out_h5ad)

            write_toml(toml_path, dataset_name, dataset_dir, test_donors)
            counts = summarize_counts(donor_codes, pert_codes, donor_code_by_value, pert_code_by_value, args.control_pert, source_donors, test_donors, row_idx)
            manifest = {
                'manifest_version': 1,
                'dataset_name': dataset_name,
                'protocol': 'donor_cytokine_coverage_global',
                'seed': args.seed,
                'coverage_k': k,
                'design': 'global_donor_coverage_natural_cell_count',
                'columns': {
                    'context_col': args.donor_col,
                    'pert_col': args.pert_col,
                    'cell_type_col': args.cell_type_col,
                    'control_pert': args.control_pert,
                },
                'source': {'input_h5ad': str(input_path), 'dataset_dir': str(dataset_dir)},
                'splits': {
                    'source_donors': source_donors,
                    'test_donors': test_donors,
                    'train_rule': 'all source donor treated/control cells are train-visible',
                    'control_rule': 'test donor PBS/control cells are visible as controls',
                    'test_rule': 'test donor non-control cytokine-treated cells are final test',
                    'drop_rule': 'donors outside source_donors plus test_donors are removed from this h5ad view',
                },
                'counts': counts,
                'toml_path': str(toml_path),
            }
            manifest_path.write_text(json.dumps(manifest, indent=2) + '\n')
            summary_path.write_text(json.dumps(counts, indent=2) + '\n')
            if args.make_envs:
                env_path = env_dir / f'k{k}_state_st_hvg.env'
                write_env(env_path, dataset_name, k, dataset_dir, toml_path, source_donors, test_donors, args)
                env_paths.append(env_path)

    if args.make_envs:
        run_all = env_root / 'run_all.sh'
        write_run_all(run_all, env_paths)
        readme = env_root / 'README.md'
        readme.write_text(f'''# Parse-PBMC Donor-Cytokine Coverage, Global Design

Generated for seed {args.seed}.

Source donor order:

```text
{', '.join(source_order)}
```

Test donors:

```text
{', '.join(test_donors)}
```

Run all k sequentially:

```bash
cd {env_root}
nohup bash run_all.sh > run_all.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

For GPU selection:

```bash
CUDA_VISIBLE_DEVICES=0 nohup bash run_all.sh > run_all_gpu0.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```
''')

    log('done')


if __name__ == '__main__':
    main()
