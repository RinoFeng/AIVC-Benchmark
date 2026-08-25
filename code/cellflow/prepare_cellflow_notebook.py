#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path


def str_to_bool(value: str) -> bool:
    lowered = value.strip().lower()
    if lowered in {"1", "true", "yes", "y", "on"}:
        return True
    if lowered in {"0", "false", "no", "n", "off"}:
        return False
    raise argparse.ArgumentTypeError(f"Invalid boolean value: {value}")


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Prepare a run-specific CellFlow notebook from a template.")
    p.add_argument("--template-path", required=True)
    p.add_argument("--output-notebook", required=True)
    p.add_argument("--mode", choices=["full", "manifest"], default="full")
    p.add_argument("--cuda-visible-devices", default="0")
    p.add_argument("--xla-mem-fraction", default="0.70")

    p.add_argument("--raw-adata-path", required=True)
    p.add_argument("--state-processed-path", required=True)
    p.add_argument("--manifest-path", required=True)
    p.add_argument("--output-dir", required=True)

    p.add_argument("--saved-logged-adata-path", required=True)
    p.add_argument("--saved-train-visible-pca-path", required=True)
    p.add_argument("--saved-val-projected-path", default="")
    p.add_argument("--saved-test-projected-path", default="")

    p.add_argument("--use-saved-logged-adata", type=str_to_bool, default=True)
    p.add_argument("--use-saved-train-visible-pca", type=str_to_bool, default=True)
    p.add_argument("--use-saved-val-test-projected", type=str_to_bool, default=False)
    p.add_argument("--write-intermediate-cache", type=str_to_bool, default=True)

    p.add_argument("--n-pcs", type=int, default=100)
    p.add_argument("--target-sum", type=float, default=1e4)
    p.add_argument("--train-batch-size", type=int, default=256)
    p.add_argument("--num-iterations", type=int, default=50000)
    p.add_argument("--valid-freq", type=int, default=5000)
    p.add_argument("--rng-seed", type=int, default=42)

    p.add_argument("--validation-profile", default="filtered_subsample")
    p.add_argument("--max-val-cells-per-condition", type=int, default=500)
    p.add_argument("--n-conditions-on-log-iteration", type=int, default=5)
    p.add_argument("--n-conditions-on-train-end", type=int, default=20)

    p.add_argument("--use-full-control-for-prediction", type=str_to_bool, default=True)
    p.add_argument("--max-pred-ctrl-cells-per-group", default="")
    p.add_argument("--write-prediction-files", type=str_to_bool, default=True)
    p.add_argument("--run-cell-eval", type=str_to_bool, default=False)
    p.add_argument("--cell-eval-profile", default="minimal")
    return p.parse_args()


def replace_cell_source(nb: dict, marker: str, new_source: str) -> None:
    for cell in nb["cells"]:
        source = "".join(cell.get("source", []))
        if marker in source:
            cell["source"] = new_source.splitlines(keepends=True)
            return
    raise ValueError(f"Could not find notebook cell containing marker: {marker}")


def main() -> None:
    args = parse_args()
    template_path = Path(args.template_path)
    output_path = Path(args.output_notebook)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    with template_path.open() as f:
        nb = json.load(f)

    env_cell = f"""import os

# Bind this notebook to a single GPU and make JAX allocation more conservative.
os.environ["CUDA_VISIBLE_DEVICES"] = "{args.cuda_visible_devices}"
os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
os.environ["XLA_PYTHON_CLIENT_ALLOCATOR"] = "platform"
os.environ["XLA_PYTHON_CLIENT_MEM_FRACTION"] = "{args.xla_mem_fraction}"

print("CUDA_VISIBLE_DEVICES =", os.environ["CUDA_VISIBLE_DEVICES"])
print("XLA_PYTHON_CLIENT_PREALLOCATE =", os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"])
print("XLA_PYTHON_CLIENT_ALLOCATOR =", os.environ["XLA_PYTHON_CLIENT_ALLOCATOR"])
print("XLA_PYTHON_CLIENT_MEM_FRACTION =", os.environ["XLA_PYTHON_CLIENT_MEM_FRACTION"])
"""
    replace_cell_source(nb, 'os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"', env_cell)

    max_pred_ctrl = "None" if args.max_pred_ctrl_cells_per_group == "" else str(int(args.max_pred_ctrl_cells_per_group))
    saved_val = f'Path("{args.saved_val_projected_path}")' if args.saved_val_projected_path else "Path('')"
    saved_test = f'Path("{args.saved_test_projected_path}")' if args.saved_test_projected_path else "Path('')"

    config_lines = [
        "from pathlib import Path",
        "",
        "# Core paths",
        f'RAW_ADATA_PATH = Path("{args.raw_adata_path}")',
        f'STATE_PROCESSED_PATH = Path("{args.state_processed_path}")',
        f'MANIFEST_PATH = Path("{args.manifest_path}")',
        f'OUTPUT_DIR = Path("{args.output_dir}")',
        "OUTPUT_DIR.mkdir(parents=True, exist_ok=True)",
        "",
        "# Cache paths",
        f'SAVED_LOGGED_ADATA_PATH = Path("{args.saved_logged_adata_path}")',
        f'SAVED_TRAIN_VISIBLE_PCA_PATH = Path("{args.saved_train_visible_pca_path}")',
        f"SAVED_VAL_PROJECTED_PATH = {saved_val}",
        f"SAVED_TEST_PROJECTED_PATH = {saved_test}",
        "",
        f"USE_SAVED_LOGGED_ADATA = {args.use_saved_logged_adata}",
        f"USE_SAVED_TRAIN_VISIBLE_PCA = {args.use_saved_train_visible_pca}",
        f"USE_SAVED_VAL_TEST_PROJECTED = {args.use_saved_val_test_projected}",
        f"WRITE_INTERMEDIATE_CACHE = {args.write_intermediate_cache}",
        "",
        "# Training config",
        f"N_PCS = {args.n_pcs}",
        f"TARGET_SUM = {args.target_sum}",
        f"TRAIN_BATCH_SIZE = {args.train_batch_size}",
        f"NUM_ITERATIONS = {args.num_iterations}",
        f"VALID_FREQ = {args.valid_freq}",
        f"RNG_SEED = {args.rng_seed}",
        "",
        "# Validation callback config",
        f"VALIDATION_PROFILE = '{args.validation_profile}'",
        f"MAX_VAL_CELLS_PER_CONDITION = {args.max_val_cells_per_condition}",
        f"N_CONDITIONS_ON_LOG_ITERATION = {args.n_conditions_on_log_iteration}",
        f"N_CONDITIONS_ON_TRAIN_END = {args.n_conditions_on_train_end}",
        "",
        "# Prediction config",
        f"USE_FULL_CONTROL_FOR_PREDICTION = {args.use_full_control_for_prediction}",
        f"MAX_PRED_CTRL_CELLS_PER_GROUP = {max_pred_ctrl}",
        "",
        "# Export / evaluation config",
        f"WRITE_PREDICTION_FILES = {args.write_prediction_files}",
        f"RUN_CELL_EVAL = {args.run_cell_eval}",
        f"CELL_EVAL_PROFILE = '{args.cell_eval_profile}'",
        "",
        'print("OUTPUT_DIR =", OUTPUT_DIR)',
        'print("USE_SAVED_LOGGED_ADATA =", USE_SAVED_LOGGED_ADATA, SAVED_LOGGED_ADATA_PATH)',
        'print("USE_SAVED_TRAIN_VISIBLE_PCA =", USE_SAVED_TRAIN_VISIBLE_PCA, SAVED_TRAIN_VISIBLE_PCA_PATH)',
        'print("VALIDATION_PROFILE =", VALIDATION_PROFILE)',
        'print("TRAIN_BATCH_SIZE =", TRAIN_BATCH_SIZE)',
    ]
    config_source = "\n".join(config_lines) + "\n"
    replace_cell_source(nb, "RAW_ADATA_PATH = Path(", config_source)

    with output_path.open("w") as f:
        json.dump(nb, f, ensure_ascii=False, indent=2)

    print(output_path)


if __name__ == "__main__":
    main()
