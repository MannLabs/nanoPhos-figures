"""Supplementary Figure 6: FACS gating for every sort used in this study.

The figure is assembled from the plot exports of CytExpert SRT (v1.2, CytoFLEX SRT). Each
plot is placed as vector graphics without changes; it is only cropped to its frame and
scaled. One row per sort, one column per sequential gate:
FSC-A/SSC-A ("cells") -> FSC-A/FSC-H ("singlets") -> DAPI V450-A ("alive" = DAPI-negative).

Rows:
  a  HeLa, µPhos sorted-cell series     sort of 2025-04-23, tube "HeLa + DAPI"
  b  HeLa, nanoPhos sorted-cell series  sort of 2025-06-13, tube "HeLa + DAPI sort"
  c  mESC 2iL                           sort of 2025-06-27, tube "2IL sort 1 - left"
  d  mESC SL                            sort of 2025-06-27, tube "2IL sort 2 - right"
  e  mESC RA                            sort of 2025-06-27, tube "SL24 sort 2 - right"

On 2025-06-27 the tube names are plate names: each plate was named after the sample in its
left half, and the sort into the right half kept that name. Plate 1 = 2iL | SL,
plate 2 = SL 24 h | RA, plate 3 = RA 24 h. The 24 h samples are not used in this study.

Input: the FACS facility folder copied unchanged into raw_data/facs/ (gitignored):
  raw_data/facs/20250423/20250423.pdf
  raw_data/facs/20250613/Export/HeLa + DAPI sort.pdf
  raw_data/facs/20250627/Export/Plots/*.pdf

Run from the repo root:  python src/facs_gating_figure.py [FACS_ROOT]
Output: figures/suppl_figure6/Suppl_Figure6_FACS_gating.pdf
"""
from __future__ import annotations

import sys
from pathlib import Path

import fitz  # PyMuPDF

FACS_ROOT = Path('raw_data/facs')
OUT = Path('figures/suppl_figure6/Suppl_Figure6_FACS_gating.pdf')

# (panel letter, export file relative to FACS_ROOT, page index, tube name on that page, row label)
ROWS = [
    ('a', '20250423/20250423.pdf', 1, 'HeLa + DAPI', ['HeLa', 'µPhos series']),
    ('b', '20250613/Export/HeLa + DAPI sort.pdf', 0, 'HeLa + DAPI sort', ['HeLa', 'nanoPhos series']),
    ('c', '20250627/Export/Plots/2IL sort 1 - left.pdf', 0, '2IL sort 1 - left', ['mESC', '2iL']),
    ('d', '20250627/Export/Plots/2IL sort 2 - right.pdf', 0, '2IL sort 2 - right', ['mESC', 'SL']),
    ('e', '20250627/Export/Plots/SL24 sort 2 - right.pdf', 0, 'SL24 sort 2 - right', ['mESC', 'RA']),
]

# Plot frames on an A4 CytExpert export page (points), with a small margin.
CLIPS = [
    fitz.Rect(14, 14, 242, 242),   # All Events: FSC-A vs SSC-A, gate "cells"
    fitz.Rect(241, 14, 470, 242),  # cells: FSC-A vs FSC-H, gate "singlets"
    fitz.Rect(20, 245, 249, 473),  # singlets: DAPI V450-A histogram, gate "alive"
]

PAGE_W = 595   # A4 width (points); the height fits the rows
LABEL_W = 92   # left column for the panel letter and the row label
TOP = 24
CELL = 158     # square slot per plot
GAP = 2


def check_tube(page: fitz.Page, tube: str, source: Path) -> None:
    """Stop if the export page is not the expected tube (wrong file or page index)."""
    if f'Tube Name: {tube}\n' not in page.get_text() + '\n':
        found = [ln for ln in page.get_text().splitlines() if ln.startswith('Tube Name:')]
        raise ValueError(f'{source}: expected tube "{tube}", found {found}')


def build(facs_root: Path = FACS_ROOT, out: Path = OUT) -> Path:
    doc = fitz.open()
    page = doc.new_page(width=PAGE_W, height=TOP + len(ROWS) * (CELL + GAP) + 12)
    for r, (letter, rel, pno, tube, label) in enumerate(ROWS):
        source = facs_root / rel
        src = fitz.open(source)
        check_tube(src[pno], tube, source)
        y0 = TOP + r * (CELL + GAP)
        page.insert_text((14, y0 + 14), letter, fontname='hebo', fontsize=12)
        for k, line in enumerate(label):
            page.insert_text((14, y0 + 34 + 12 * k), line, fontname='helv', fontsize=9)
        for c, clip in enumerate(CLIPS):
            x0 = LABEL_W + c * (CELL + GAP)
            page.show_pdf_page(fitz.Rect(x0, y0, x0 + CELL, y0 + CELL), src, pno, clip=clip)
    out.parent.mkdir(parents=True, exist_ok=True)
    doc.save(out)
    return out


if __name__ == '__main__':
    root = Path(sys.argv[1]) if len(sys.argv) > 1 else FACS_ROOT
    print(build(root))
