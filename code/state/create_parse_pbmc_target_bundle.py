#!/usr/bin/env python3
from __future__ import annotations

import argparse
import re
from pathlib import Path


PROJECT_ROOT = Path("/data/zyfeng/State")
ENV_ROOT = PROJECT_ROOT / "Script" / "env_files" / "generated_parse_pbmc_runs"


def slugify(value: str) -> str:
    value = value.strip()
    value = value.replace("/", "_")
    value = re.sub(r"[^A-Za-z0-9._-]+", "_", value)
    value = re.sub(r"_+", "_", value)
    return value.strip("_")


def build_env_content(
    *,
    context_kind: str,
    protocol: str,
    target_context: str,
    run_tag: str,
    alpha: str | None,
    seed: int,
) -> str:
    if context_kind == "celltype":
        dataset = "parse_pbmc"
        context_col = "cell_type"
        batch_col = "donor"
    else:
        dataset = "parse_pbmc_donorctx"
        context_col = "donor"
        batch_col = "cell_type"

    lines = [
        'PROJECT_ROOT="/data/zyfeng/State"',
        'MODEL="state"',
        'MODEL_CONFIG_NAME="state"',
        f'DATASET="{dataset}"',
        f'PROTOCOL="{protocol}"',
        f'SEED="{seed}"',
        f'RUN_TAG="{run_tag}"',
        "",
        'RAW_ADATA_PATH="/data_fast/jony/AIVC/datasets/Parse_PBMC/Parse_10M_PBMC_cytokines.h5ad"',
        'METADATA_PATH="${RAW_ADATA_PATH}"',
        'STATE_DATASET_DIR="/data/zyfeng/State/Parse_PBMC/data/processed_data"',
        "",
        f'CONTEXT_COL="{context_col}"',
        'PERT_COL="cytokine"',
        'CONTROL_PERT="PBS"',
        f'BATCH_COL="{batch_col}"',
        'MIN_CELLS_PER_COMBO="20"',
        "",
        f'TARGET_CONTEXT="{target_context}"',
    ]

    if protocol == "fewshot":
        lines.extend(
            [
                f'ALPHA="{alpha}"',
                'VAL_FRAC="0.1"',
            ]
        )
    else:
        lines.append('VAL_CONTEXTS=""')

    lines.extend(
        [
            "",
            'CONDA_ENV="state_env"',
            'WANDB_MODE="disabled"',
            'NUMBA_CACHE_DIR="${PROJECT_ROOT}/tmp/numba_cache"',
            'MPLCONFIGDIR="${PROJECT_ROOT}/tmp/matplotlib_cache"',
            "",
            'NUM_HVGS="2000"',
            'EMBED_KEY="X_hvg"',
            'OUTPUT_SPACE="gene"',
            'DATA_NUM_WORKERS="16"',
            'TRAIN_MAX_STEPS="80000"',
            'TRAIN_CKPT_EVERY_N_STEPS="2000"',
            'TRAIN_BATCH_SIZE="32"',
            'TRAIN_LR="3e-4"',
            'CELL_SET_LEN="512"',
            'MODEL_HIDDEN_DIM="768"',
            'MODEL_BATCH_ENCODER="true"',
            'STATE_TRAIN_EXTRA_ARGS="training.val_freq=1000 model.kwargs.n_encoder_layers=4 model.kwargs.n_decoder_layers=4 model.kwargs.transformer_backbone_key=llama model.kwargs.transformer_backbone_kwargs.num_attention_heads=12"',
            'PREDICT_CHECKPOINT="best.ckpt"',
        ]
    )

    return "\n".join(lines) + "\n"


def build_prepare_env(
    *,
    context_kind: str,
    protocol: str,
    target_context: str,
    alpha: str | None,
    seed: int,
) -> str:
    text = build_env_content(
        context_kind=context_kind,
        protocol=protocol,
        target_context=target_context,
        run_tag="prepare_only",
        alpha=alpha,
        seed=seed,
    )
    text += '\nRUN_SPLIT_BUILD="1"\nRUN_SPLIT_VALIDATE="1"\nRUN_PREPROCESS="0"\nRUN_TRAIN="0"\nRUN_PREDICT="0"\n'
    return text


def build_train_env(
    *,
    context_kind: str,
    protocol: str,
    target_context: str,
    alpha: str | None,
    seed: int,
) -> str:
    ctx_slug = slugify(target_context).lower()
    alpha_part = f"_alpha{alpha.replace('.', '')}" if alpha else ""
    run_tag = f"{context_kind}_{ctx_slug}_{protocol}{alpha_part}_hf_like"
    text = build_env_content(
        context_kind=context_kind,
        protocol=protocol,
        target_context=target_context,
        run_tag=run_tag,
        alpha=alpha,
        seed=seed,
    )
    text += '\nRUN_SPLIT_BUILD="1"\nRUN_SPLIT_VALIDATE="1"\nRUN_PREPROCESS="0"\nRUN_TRAIN="1"\nRUN_PREDICT="1"\n'
    return text


def build_baseline_script(
    *,
    context_kind: str,
    protocol: str,
    target_context: str,
    alpha: str | None,
    seed: int,
) -> str:
    if context_kind == "celltype":
        dataset = "parse_pbmc"
        baseline_prefix = "celltype_context"
    else:
        dataset = "parse_pbmc_donorctx"
        baseline_prefix = "donor_context"

    alpha_label = alpha if protocol == "fewshot" else "na"
    alpha_dir = alpha if protocol == "fewshot" else None
    out_dir = PROJECT_ROOT / "results" / "baselines" / "parse_pbmc" / baseline_prefix / protocol / target_context
    if alpha_dir is not None:
        out_dir = out_dir / f"alpha_{alpha_dir}"
    out_dir = out_dir / f"seed_{seed}"

    manifest_dir = PROJECT_ROOT / "splits" / dataset / protocol / target_context / f"alpha_{alpha_label}" / f"seed_{seed}"
    manifest_name = f"{dataset}_{protocol}_seed{seed}_manifest.json"
    manifest_path = manifest_dir / manifest_name

    return f"""#!/usr/bin/env bash
set -euo pipefail

OUT_DIR="${{OUT_DIR:-{out_dir}}}"
MANIFEST_PATH="${{MANIFEST_PATH:-{manifest_path}}}"
ADATA_PATH="${{ADATA_PATH:-/data/zyfeng/State/Parse_PBMC/data/processed_data/train_data.h5ad}}"

mkdir -p "${{OUT_DIR}}"
/home/ziyao_feng/miniforge3/envs/state_env/bin/python /data/zyfeng/State/Script/compute_mean_baselines.py \\
  --adata-path "${{ADATA_PATH}}" \\
  --manifest-path "${{MANIFEST_PATH}}" \\
  --output-dir "${{OUT_DIR}}" \\
  --baseline all \\
  --profile minimal
"""


def build_run_all(prepare_name: str, train_name: str, baseline_name: str) -> str:
    return f"""#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")" && pwd)"

bash /data/zyfeng/State/Script/Pipeline_use_env.sh "${{ROOT}}/{prepare_name}"
bash /data/zyfeng/State/Script/Pipeline_use_env.sh "${{ROOT}}/{train_name}"
bash "${{ROOT}}/{baseline_name}"
"""


def main() -> None:
    parser = argparse.ArgumentParser(description="Create a reusable Parse_PBMC target run bundle.")
    parser.add_argument("--context-kind", choices=["celltype", "donor"], required=True)
    parser.add_argument("--protocol", choices=["fewshot", "zeroshot"], required=True)
    parser.add_argument("--target-context", required=True)
    parser.add_argument("--alpha", default="0.3", help="Few-shot alpha; ignored for zeroshot.")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--bundle-name", default=None, help="Optional output directory name.")
    args = parser.parse_args()

    alpha = args.alpha if args.protocol == "fewshot" else None
    target_slug = slugify(args.target_context)
    default_name = f"parse_pbmc_{args.context_kind}_{target_slug}_{args.protocol}"
    bundle_name = args.bundle_name or default_name

    out_dir = ENV_ROOT / bundle_name
    out_dir.mkdir(parents=True, exist_ok=True)

    prepare_name = "00_prepare.env"
    train_name = "01_train.env"
    baseline_name = "02_run_baseline.sh"

    (out_dir / prepare_name).write_text(
        build_prepare_env(
            context_kind=args.context_kind,
            protocol=args.protocol,
            target_context=args.target_context,
            alpha=alpha,
            seed=args.seed,
        )
    )
    (out_dir / train_name).write_text(
        build_train_env(
            context_kind=args.context_kind,
            protocol=args.protocol,
            target_context=args.target_context,
            alpha=alpha,
            seed=args.seed,
        )
    )
    baseline_path = out_dir / baseline_name
    baseline_path.write_text(
        build_baseline_script(
            context_kind=args.context_kind,
            protocol=args.protocol,
            target_context=args.target_context,
            alpha=alpha,
            seed=args.seed,
        )
    )
    baseline_path.chmod(0o755)

    run_all_path = out_dir / "run_all.sh"
    run_all_path.write_text(build_run_all(prepare_name, train_name, baseline_name))
    run_all_path.chmod(0o755)

    readme = out_dir / "README.md"
    readme.write_text(
        "\n".join(
            [
                f"# {bundle_name}",
                "",
                f"- context_kind: `{args.context_kind}`",
                f"- protocol: `{args.protocol}`",
                f"- target_context: `{args.target_context}`",
                f"- seed: `{args.seed}`",
                f"- alpha: `{alpha if alpha is not None else 'NA'}`",
                "",
                "## Usage",
                "",
                "```bash",
                f"cd {out_dir}",
                "bash run_all.sh",
                "```",
                "",
                "日志建议单独重定向，例如：",
                "",
                "```bash",
                f"cd {out_dir}",
                "nohup bash run_all.sh > run_all.log 2>&1 &",
                "```",
            ]
        )
        + "\n"
    )

    print(out_dir)


if __name__ == "__main__":
    main()
