#!/usr/bin/env python3
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import render
OUT = HERE.parent / "wellDA-seq.html"
OUT.write_text(render(
    chem, compact_first_view=True, collapse_precursors=True, link_readout=True,
    first_view=(("atac_library", "gap_filled"), ("dna_library", "dna_aliquot")),
), encoding="utf-8")
print(f"wrote {OUT}")
