#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import render

OUT = HERE.parent / "change-seq.html"
OUT.write_text(render(
    chem, compact_first_view=True, link_readout=True, collapse_precursors=True,
    first_view=(("index_library", "addressable"),),
), encoding="utf-8")
print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
