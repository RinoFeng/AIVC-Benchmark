#!/usr/bin/env python3
"""Dependency-free structural validation for the AIVC benchmark repository."""

from __future__ import annotations

import csv
import py_compile
import re
import subprocess
import sys
from pathlib import Path
from urllib.parse import unquote


ROOT = Path(__file__).resolve().parents[1]
MAX_FILE_BYTES = 95 * 1024 * 1024
FORBIDDEN_SUFFIXES = {
    ".h5ad",
    ".h5",
    ".hdf5",
    ".ckpt",
    ".pt",
    ".pth",
    ".safetensors",
    ".joblib",
    ".pkl",
    ".pickle",
    ".npy",
    ".npz",
}
REQUIRED_FILES = [
    "README.md",
    "CONTRIBUTING.md",
    "Makefile",
    "configs/README.md",
    "environment/README.md",
    "docs/benchmark_overview.md",
    "docs/evaluation_protocol.md",
    "docs/model_parameters.md",
    "docs/reproduction_guide.md",
    "docs/script_reference.md",
    "docs/code_catalog.md",
    "docs/testing_workflow_report.md",
    "docs/results_catalog.md",
    "docs/known_limitations.md",
    "configs/tasks/parse_pbmc_donor_zeroshot.yaml",
    "configs/tasks/parse_pbmc_celltype_zeroshot.yaml",
    "configs/evaluation/common_hvg2000.yaml",
    "configs/evaluation/native_space.yaml",
]
CORE_PYTHON = [
    "code/state/build_split_manifest.py",
    "code/state/validate_split_manifest.py",
    "code/state/extract_h5ad_to_gene_list_clean.py",
    "code/state/fit_frozen_eval_pca_from_h5ad.py",
    "code/state/sample_stack_h5ad_pair_matched_stratified.py",
    "code/state/compute_cell_eval_plus_delta_metrics.py",
    "code/state/compute_cell_eval_plus_distribution_metrics.py",
    "code/state/compute_cell_eval_plus_de_recovery_metrics.py",
    "tools/build_code_catalog.py",
]
EXPECTED_MODELS = {
    "Context mean",
    "Perturbation mean",
    "CellFlow",
    "PerturbDiff",
    "ST+HVG",
    "ST+SE",
    "Stack matched",
}
MD_LINK_RE = re.compile(r"(?<!!)\[[^\]]*\]\(([^)]+)\)")


class Validation:
    def __init__(self) -> None:
        self.errors: list[str] = []
        self.warnings: list[str] = []

    def error(self, message: str) -> None:
        self.errors.append(message)

    def warn(self, message: str) -> None:
        self.warnings.append(message)


def iter_repo_files() -> list[Path]:
    return sorted(
        path
        for path in ROOT.rglob("*")
        if path.is_file() and ".git" not in path.relative_to(ROOT).parts
    )


def validate_required(v: Validation) -> None:
    for rel in REQUIRED_FILES:
        if not (ROOT / rel).is_file():
            v.error(f"missing required file: {rel}")


def validate_configs(v: Validation) -> None:
    for path in sorted((ROOT / "configs").rglob("*.yaml")):
        text = path.read_text(encoding="utf-8")
        rel = path.relative_to(ROOT)
        if not re.search(r"(?m)^schema_version:\s*\S+", text):
            v.error(f"{rel}: missing schema_version")
        if path.parent.name == "models" and "model_id:" not in text and "models:" not in text:
            v.error(f"{rel}: missing model_id/models")
        if path.parent.name == "tasks" and "task_id:" not in text:
            v.error(f"{rel}: missing task_id")
        if path.parent.name == "evaluation" and "protocol_id:" not in text:
            v.error(f"{rel}: missing protocol_id")
        if "\t" in text:
            v.error(f"{rel}: YAML contains tab indentation")


def validate_markdown_links(v: Validation) -> None:
    for path in sorted(ROOT.rglob("*.md")):
        if ".git" in path.relative_to(ROOT).parts:
            continue
        for line_no, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
            for raw_target in MD_LINK_RE.findall(line):
                target = raw_target.strip().split(" ", 1)[0]
                if target.startswith(("http://", "https://", "mailto:", "#")):
                    continue
                target = unquote(target.split("#", 1)[0])
                if not target:
                    continue
                resolved = (path.parent / target).resolve()
                if not resolved.exists():
                    rel = path.relative_to(ROOT)
                    v.error(f"{rel}:{line_no}: broken local link: {raw_target}")


def validate_shell(v: Validation) -> None:
    for path in sorted(list((ROOT / "code").rglob("*.sh")) + list((ROOT / "workflows").rglob("*.sh")) + list((ROOT / "tools").rglob("*.sh"))):
        result = subprocess.run(["bash", "-n", str(path)], capture_output=True, text=True)
        if result.returncode:
            v.error(f"{path.relative_to(ROOT)}: bash -n failed: {result.stderr.strip()}")


def validate_python(v: Validation) -> None:
    cache_root = Path("/tmp/aivc_benchmark_pycompile")
    cache_root.mkdir(parents=True, exist_ok=True)
    for rel in CORE_PYTHON + ["tools/validate_benchmark_repo.py"]:
        path = ROOT / rel
        if not path.is_file():
            v.error(f"missing core Python file: {rel}")
            continue
        try:
            py_compile.compile(str(path), cfile=str(cache_root / (path.stem + ".pyc")), doraise=True)
        except py_compile.PyCompileError as exc:
            v.error(f"{rel}: py_compile failed: {exc.msg}")


def validate_repository_size(v: Validation) -> None:
    for path in iter_repo_files():
        rel = path.relative_to(ROOT)
        if path.suffix.lower() in FORBIDDEN_SUFFIXES:
            v.error(f"forbidden data/model artifact committed: {rel}")
        size = path.stat().st_size
        if size > MAX_FILE_BYTES:
            v.error(f"file exceeds 95 MiB Git safety limit: {rel} ({size / 2**20:.1f} MiB)")


def validate_result_coverage(v: Validation) -> None:
    result_root = ROOT / "artifacts/parse_pbmc_all_completed_metrics_report_20260819"
    for name in [
        "main_common_hvg2000_task_model_summary_wide.csv",
        "main_native_space_task_model_summary_wide.csv",
    ]:
        path = result_root / name
        if not path.is_file():
            v.error(f"missing main result table: {path.relative_to(ROOT)}")
            continue
        with path.open(newline="", encoding="utf-8-sig") as handle:
            rows = list(csv.DictReader(handle))
        for task in ("donor", "celltype"):
            observed = {row.get("model", "") for row in rows if row.get("task") == task}
            missing = EXPECTED_MODELS - observed
            if missing:
                v.error(f"{name}: {task} missing models: {sorted(missing)}")


def main() -> int:
    validation = Validation()
    validate_required(validation)
    validate_configs(validation)
    validate_markdown_links(validation)
    validate_shell(validation)
    validate_python(validation)
    validate_repository_size(validation)
    validate_result_coverage(validation)

    print(f"Validated repository: {ROOT}")
    print(f"Files checked: {len(iter_repo_files())}")
    for warning in validation.warnings:
        print(f"WARNING: {warning}")
    for error in validation.errors:
        print(f"ERROR: {error}")
    if validation.errors:
        print(f"Validation failed with {len(validation.errors)} error(s).")
        return 1
    print("Validation passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
