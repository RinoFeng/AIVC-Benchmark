#!/usr/bin/env python3
from __future__ import annotations

import argparse
import io
import re
import textwrap
from pathlib import Path
from typing import Dict, List, Tuple

from PIL import Image

A4_W, A4_H = 595.0, 842.0
MARGIN_L, MARGIN_R, MARGIN_T, MARGIN_B = 42.0, 42.0, 42.0, 42.0
PAGE_W = A4_W - MARGIN_L - MARGIN_R


def visual_width(s: str) -> float:
    w = 0.0
    for ch in s:
        if ord(ch) < 128:
            w += 0.55
        else:
            w += 1.0
    return w


def wrap_visual(s: str, max_units: float) -> List[str]:
    if not s:
        return [""]
    out, cur, w = [], [], 0.0
    for ch in s:
        cw = 0.55 if ord(ch) < 128 else 1.0
        if w + cw > max_units and cur:
            out.append("".join(cur))
            cur, w = [ch], cw
        else:
            cur.append(ch)
            w += cw
    if cur:
        out.append("".join(cur))
    return out


def pdf_hex_text(s: str) -> str:
    # Use UTF-16BE/CID text. Avoid chars outside BMP by replacing them.
    safe = ''.join(ch if ord(ch) <= 0xFFFF else '?' for ch in s)
    return safe.encode('utf-16-be').hex().upper()


def escape_pdf_string(s: str) -> str:
    return s.replace('\\', '\\\\').replace('(', '\\(').replace(')', '\\)')


class PDF:
    def __init__(self):
        self.objects: List[bytes] = []
        self.pages: List[int] = []
        self.images: Dict[Path, Tuple[int, int, int]] = {}
        self.font_obj = None
        self.pages_obj = None

    def add_obj(self, data: bytes | str) -> int:
        if isinstance(data, str):
            data = data.encode('latin1')
        self.objects.append(data)
        return len(self.objects)

    def reserve_obj(self) -> int:
        self.objects.append(b'')
        return len(self.objects)

    def set_obj(self, objnum: int, data: bytes | str):
        if isinstance(data, str):
            data = data.encode('latin1')
        self.objects[objnum - 1] = data

    def add_image(self, path: Path) -> Tuple[str, int, int, int]:
        path = path.resolve()
        if path in self.images:
            obj, w, h = self.images[path]
            return f"Im{obj}", obj, w, h
        with Image.open(path) as im:
            im = im.convert('RGB')
            w, h = im.size
            bio = io.BytesIO()
            im.save(bio, format='JPEG', quality=85, optimize=True)
            data = bio.getvalue()
        stream = (
            f"<< /Type /XObject /Subtype /Image /Width {w} /Height {h} "
            f"/ColorSpace /DeviceRGB /BitsPerComponent 8 /Filter /DCTDecode /Length {len(data)} >>\nstream\n"
        ).encode('latin1') + data + b"\nendstream"
        obj = self.add_obj(stream)
        self.images[path] = (obj, w, h)
        return f"Im{obj}", obj, w, h

    def add_page(self, ops: List[str], image_objs: List[Tuple[str, int]]) -> None:
        content = "\n".join(ops).encode('latin1')
        content_obj = self.add_obj(f"<< /Length {len(content)} >>\nstream\n".encode('latin1') + content + b"\nendstream")
        xobjs = " ".join(f"/{name} {obj} 0 R" for name, obj in image_objs)
        resources = f"<< /Font << /F1 {self.font_obj} 0 R >>"
        if xobjs:
            resources += f" /XObject << {xobjs} >>"
        resources += " >>"
        page = self.add_obj(
            f"<< /Type /Page /Parent {self.pages_obj} 0 R /MediaBox [0 0 {A4_W:.1f} {A4_H:.1f}] "
            f"/Resources {resources} /Contents {content_obj} 0 R >>"
        )
        self.pages.append(page)

    def finalize(self, out: Path):
        kids = " ".join(f"{p} 0 R" for p in self.pages)
        self.set_obj(self.pages_obj, f"<< /Type /Pages /Kids [ {kids} ] /Count {len(self.pages)} >>")
        catalog = self.add_obj(f"<< /Type /Catalog /Pages {self.pages_obj} 0 R >>")
        info = self.add_obj("<< /Producer (Codex basic markdown PDF exporter) >>")
        offsets = []
        body = io.BytesIO()
        body.write(b"%PDF-1.4\n%\xe2\xe3\xcf\xd3\n")
        for i, obj in enumerate(self.objects, 1):
            offsets.append(body.tell())
            body.write(f"{i} 0 obj\n".encode('latin1'))
            body.write(obj)
            body.write(b"\nendobj\n")
        xref_pos = body.tell()
        body.write(f"xref\n0 {len(self.objects)+1}\n".encode('latin1'))
        body.write(b"0000000000 65535 f \n")
        for off in offsets:
            body.write(f"{off:010d} 00000 n \n".encode('latin1'))
        body.write(
            f"trailer\n<< /Size {len(self.objects)+1} /Root {catalog} 0 R /Info {info} 0 R >>\nstartxref\n{xref_pos}\n%%EOF\n".encode('latin1')
        )
        out.write_bytes(body.getvalue())


def parse_markdown(md: Path):
    lines = md.read_text(encoding='utf-8').splitlines()
    in_code = False
    for raw in lines:
        if raw.startswith('```'):
            in_code = not in_code
            yield ('code_toggle', raw)
            continue
        m = re.match(r'!\[[^\]]*\]\(([^)]+)\)', raw.strip())
        if (not in_code) and m:
            yield ('image', m.group(1))
            continue
        if in_code:
            yield ('code', raw)
        elif raw.startswith('#'):
            level = len(raw) - len(raw.lstrip('#'))
            yield ('heading', (level, raw[level:].strip()))
        elif raw.startswith('|'):
            yield ('table', raw)
        elif raw.strip() == '':
            yield ('blank', '')
        else:
            yield ('text', raw)


def convert(md: Path, out: Path):
    pdf = PDF()
    pdf.pages_obj = pdf.reserve_obj()
    # Standard Simplified Chinese CID font. Not embedded; most PDF readers substitute it.
    cid = pdf.add_obj("<< /Type /FontDescriptor /FontName /STSong-Light /Flags 6 /FontBBox [0 -200 1000 900] /ItalicAngle 0 /Ascent 880 /Descent -120 /CapHeight 700 /StemV 80 >>")
    descendant = pdf.add_obj(f"<< /Type /Font /Subtype /CIDFontType0 /BaseFont /STSong-Light /CIDSystemInfo << /Registry (Adobe) /Ordering (GB1) /Supplement 2 >> /FontDescriptor {cid} 0 R >>")
    pdf.font_obj = pdf.add_obj(f"<< /Type /Font /Subtype /Type0 /BaseFont /STSong-Light /Encoding /UniGB-UCS2-H /DescendantFonts [ {descendant} 0 R ] >>")

    ops: List[str] = []
    img_refs: Dict[str, int] = {}
    y = A4_H - MARGIN_T
    base_dir = md.parent

    def new_page():
        nonlocal ops, img_refs, y
        if ops:
            pdf.add_page(ops, list(img_refs.items()))
        ops = []
        img_refs = {}
        y = A4_H - MARGIN_T

    def ensure(h):
        nonlocal y
        if y - h < MARGIN_B:
            new_page()

    def add_line(text: str, size: float = 9.0, indent: float = 0.0, leading: float | None = None):
        nonlocal y
        if leading is None:
            leading = size * 1.45
        ensure(leading)
        x = MARGIN_L + indent
        ops.append(f"BT /F1 {size:.2f} Tf {x:.2f} {y:.2f} Td <{pdf_hex_text(text)}> Tj ET")
        y -= leading

    def add_wrapped(text: str, size: float = 9.0, indent: float = 0.0):
        max_units = (PAGE_W - indent) / (size * 0.52)
        for part in wrap_visual(text, max_units):
            add_line(part, size=size, indent=indent)

    for typ, val in parse_markdown(md):
        if typ == 'blank':
            y -= 5
            if y < MARGIN_B:
                new_page()
        elif typ == 'heading':
            level, text = val
            size = 17 if level == 1 else 14 if level == 2 else 11.5
            y -= 4
            add_wrapped(text, size=size)
            y -= 2
        elif typ == 'code_toggle':
            y -= 2
        elif typ == 'code':
            add_wrapped(val, size=7.2, indent=10)
        elif typ == 'table':
            add_wrapped(val, size=6.5, indent=4)
        elif typ == 'image':
            rel = val.strip()
            img_path = (base_dir / rel).resolve()
            if not img_path.exists():
                add_wrapped(f"[Image missing: {rel}]", size=8.0)
                continue
            name, obj, iw, ih = pdf.add_image(img_path)
            max_w, max_h = PAGE_W, 260.0
            scale = min(max_w / iw, max_h / ih, 1.0)
            w, h = iw * scale, ih * scale
            ensure(h + 20)
            x = MARGIN_L + (PAGE_W - w) / 2
            y -= h
            ops.append(f"q {w:.2f} 0 0 {h:.2f} {x:.2f} {y:.2f} cm /{name} Do Q")
            img_refs[name] = obj
            y -= 14
        else:
            add_wrapped(str(val), size=8.8)
    new_page()
    pdf.finalize(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('markdown', type=Path)
    ap.add_argument('output', type=Path)
    args = ap.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    convert(args.markdown, args.output)
    print(args.output)

if __name__ == '__main__':
    main()
