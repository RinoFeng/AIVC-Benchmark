#!/usr/bin/env python3
from __future__ import annotations

import csv
import re
import shutil
import tarfile
from pathlib import Path

REPORT = Path('/data/zyfeng/State/results/summary/parse_pbmc_protocol_20260730/parse_pbmc_virtual_cell_protocol_zh.md')
PDF = REPORT.with_suffix('.pdf')
BASE = REPORT.parent
BUNDLE_ROOT = BASE / 'parse_pbmc_virtual_cell_protocol_bundle'
ASSETS = BUNDLE_ROOT / 'assets'
OUT_MD = BUNDLE_ROOT / 'parse_pbmc_virtual_cell_protocol_zh.portable.md'
OUT_TAR = BASE / 'parse_pbmc_virtual_cell_protocol_bundle.tar.gz'

IMAGE_RE = re.compile(r'!\[([^\]]*)\]\(([^)]+)\)')


def safe_rel_for_asset(src: Path) -> Path:
    try:
        rel = src.resolve().relative_to('/data/zyfeng/State/results/summary')
    except ValueError:
        rel = Path(src.name)
    # Keep subdirectory structure for readability, remove parent traversals.
    parts = [p for p in rel.parts if p not in ('..', '.')]
    return Path(*parts)


def resolve_link(link: str) -> Path | None:
    if link.startswith(('http://', 'https://', '#', 'mailto:')):
        return None
    p = Path(link)
    if p.is_absolute():
        return p
    return (BASE / p).resolve()


def main() -> None:
    text = REPORT.read_text()
    BUNDLE_ROOT.mkdir(parents=True, exist_ok=True)
    ASSETS.mkdir(parents=True, exist_ok=True)

    copied = []
    missing = []

    def replace_image(match: re.Match[str]) -> str:
        alt, link = match.group(1), match.group(2)
        src = resolve_link(link)
        if src is None:
            return match.group(0)
        if not src.exists():
            missing.append({'link': link, 'resolved': str(src)})
            return match.group(0)
        rel_asset = safe_rel_for_asset(src)
        dst = ASSETS / rel_asset
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)
        copied.append({'alt': alt, 'original_link': link, 'source': str(src), 'bundle_path': str(Path('assets') / rel_asset)})
        return f'![{alt}]({Path("assets") / rel_asset})'

    portable_text = IMAGE_RE.sub(replace_image, text)
    OUT_MD.write_text(portable_text)
    shutil.copy2(REPORT, BUNDLE_ROOT / REPORT.name)
    if PDF.exists():
        shutil.copy2(PDF, BUNDLE_ROOT / PDF.name)

    with (BUNDLE_ROOT / 'image_manifest.csv').open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=['alt', 'original_link', 'source', 'bundle_path'])
        writer.writeheader()
        writer.writerows(copied)
    with (BUNDLE_ROOT / 'missing_images.csv').open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=['link', 'resolved'])
        writer.writeheader()
        writer.writerows(missing)

    readme = f'''# Portable Report Bundle\n\nOpen this file locally:\n\n```text\nparse_pbmc_virtual_cell_protocol_zh.portable.md\n```\n\nIncluded:\n\n- `parse_pbmc_virtual_cell_protocol_zh.portable.md`: image links rewritten to local `assets/`.\n- `{REPORT.name}`: original server-path Markdown.\n- `{PDF.name if PDF.exists() else 'PDF not found'}`: existing PDF copy; regenerate if you need latest Markdown changes reflected.\n- `assets/`: copied linked figures.\n- `image_manifest.csv`: image source mapping.\n- `missing_images.csv`: image links that could not be copied.\n\nCopied images: {len(copied)}\nMissing images: {len(missing)}\n'''
    (BUNDLE_ROOT / 'README.md').write_text(readme)

    if OUT_TAR.exists():
        OUT_TAR.unlink()
    with tarfile.open(OUT_TAR, 'w:gz') as tar:
        tar.add(BUNDLE_ROOT, arcname=BUNDLE_ROOT.name)

    print('Bundle dir:', BUNDLE_ROOT)
    print('Bundle tar:', OUT_TAR)
    print('Copied images:', len(copied))
    print('Missing images:', len(missing))
    if missing:
        for m in missing:
            print('MISSING:', m['link'], '->', m['resolved'])


if __name__ == '__main__':
    main()
