#!/usr/bin/env python3
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import render
OUT = HERE.parent / "butt-seq.html"
OUT.write_text(render(chem, compact_first_view=True, link_readout=True,
                      first_view=(("sequencing_library", "nascent_rna"),)),
               encoding="utf-8")
print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
