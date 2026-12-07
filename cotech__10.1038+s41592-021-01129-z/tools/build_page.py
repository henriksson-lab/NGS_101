#!/usr/bin/env python3
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import render
OUT = HERE.parent / "cotech.html"
if __name__ == "__main__":
    page = render(
        chem, compact_first_view=True, link_readout=True,
        first_view=(("dna_library", "firstwell_tagged"), ("rna_library", "firstwell_tagged")),
    )
    OUT.write_text(page, encoding="utf-8")
    print(f"wrote {OUT}")
