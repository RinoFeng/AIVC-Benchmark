#!/usr/bin/env python3
"""Generate a searchable Markdown catalog for every Python and Shell script."""

from __future__ import annotations

import ast
import re
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "docs/code_catalog.md"
SCRIPT_ROOTS = [ROOT / "code", ROOT / "workflows", ROOT / "tools"]


def clean(text: str) -> str:
    text = " ".join(text.strip().split())
    return text.replace("|", "\\|")


def python_description(path: Path, source: str) -> str:
    try:
        module = ast.parse(source)
        doc = ast.get_docstring(module, clean=False)
    except SyntaxError:
        doc = None
    if doc:
        first_line = next((line for line in doc.splitlines() if line.strip()), "")
        if first_line:
            return clean(first_line)
    return clean(path.stem.replace("_", " "))


def shell_description(path: Path, source: str) -> str:
    comments = []
    for line in source.splitlines()[1:20]:
        stripped = line.strip()
        if stripped.startswith("#"):
            value = stripped.lstrip("#").strip()
            if value and not value.lower().startswith(("usage:", "required:", "optional:")):
                comments.append(value)
        elif stripped and not stripped.startswith(("set ", "source ")):
            break
    return clean(comments[0]) if comments else clean(path.stem.replace("_", " "))


def invocation(path: Path, source: str) -> str:
    rel = path.relative_to(ROOT).as_posix()
    if path.suffix == ".py":
        if "ArgumentParser" in source or "argparse" in source:
            return f"`python {rel} --help`"
        return f"`python {rel}` (inspect file constants first)"

    for line in source.splitlines()[:80]:
        if ":?Usage:" in line:
            usage = line.split(":?Usage:", 1)[1].split("}", 1)[0]
            return f"`{clean(usage)}`"
        stripped = line.strip()
        if stripped.lower().startswith("# usage:"):
            return f"`{clean(stripped.split(':', 1)[1])}`"
    if re.search(r"^[A-Z][A-Z0-9_]*=\"?\$\{", source, re.MULTILINE) or ": \"${" in source:
        return f"environment variables + `bash {rel}`"
    return f"`bash {rel}` (inspect header/path variables first)"


def category(path: Path) -> str:
    rel = path.relative_to(ROOT)
    if rel.parts[0] == "tools":
        return "Repository tools"
    if rel.parts[0] == "workflows":
        if "cellflow" in rel.parts[1]:
            return "Workflow: CellFlow"
        if "extra_metrics" in rel.parts[1]:
            return "Workflow: extra metrics"
        return "Workflow: State / Parse-PBMC"
    if rel.parts[:2] == ("code", "cellflow"):
        return "Core code: CellFlow"

    name = path.name.lower()
    if any(token in name for token in ("compute_cell_eval", "cell_eval_plus", "fit_frozen")):
        return "Core code: evaluation"
    if any(token in name for token in ("split", "sort", "extract", "filter", "inspect", "validate_h5ad", "sample_h5ad")):
        return "Core code: data utilities"
    if any(token in name for token in ("plot", "summarize", "compare", "analyze", "generate", "report")):
        return "Core code: analysis and reporting"
    if "baseline" in name:
        return "Core code: baselines"
    return "Core code: other"


def main() -> None:
    grouped: dict[str, list[tuple[str, str, str]]] = defaultdict(list)
    for root in SCRIPT_ROOTS:
        for path in sorted(root.rglob("*")):
            if not path.is_file() or path.suffix not in {".py", ".sh"}:
                continue
            source = path.read_text(encoding="utf-8", errors="replace")
            description = python_description(path, source) if path.suffix == ".py" else shell_description(path, source)
            grouped[category(path)].append(
                (path.relative_to(ROOT).as_posix(), description, invocation(path, source))
            )

    lines = [
        "# 全量代码目录",
        "",
        "> 由 `python tools/build_code_catalog.py` 自动生成。核心脚本的可靠示例见",
        "> [`script_reference.md`](script_reference.md)。无统一 CLI 的历史脚本可能包含服务器绝对路径，",
        "> 执行前必须先检查文件顶部常量，不能把本目录当作可直接批量运行的命令清单。",
        "",
    ]
    total = 0
    for section in sorted(grouped):
        rows = grouped[section]
        total += len(rows)
        lines.extend(
            [
                f"## {section}",
                "",
                "| 文件 | 用途 | 调用入口 |",
                "|---|---|---|",
            ]
        )
        for rel, description, call in rows:
            lines.append(f"| [`{rel}`](../{rel}) | {description} | {call} |")
        lines.append("")

    lines.extend(
        [
            "## 维护说明",
            "",
            f"当前索引共 {total} 个 Python/Shell 文件。新增、重命名或删除脚本后运行：",
            "",
            "```bash",
            "make catalog",
            "make validate",
            "```",
            "",
        ]
    )
    OUTPUT.write_text("\n".join(lines), encoding="utf-8")
    print(f"Wrote {OUTPUT} with {total} scripts")


if __name__ == "__main__":
    main()
