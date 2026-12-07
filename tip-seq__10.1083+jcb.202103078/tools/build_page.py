#!/usr/bin/env python3
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import render
OUT = HERE.parent / "tip-seq.html"
page = render(
    chem, compact_first_view=True, link_readout=True,
    first_view=(("sequencing_library", "filled_tagged_dna"),),
)
OUT.write_text(page, encoding="utf-8")
print(f"wrote {OUT}")
