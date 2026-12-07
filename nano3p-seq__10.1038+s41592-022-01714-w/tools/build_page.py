#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path.insert(0,str(H.parents[1]/"lib"))
from batch_page import render
import chem
OUT=H.parent/"nano3p-seq.html"
if __name__ == "__main__":
    OUT.write_text(render(chem, compact_first_view=True, link_readout=True,
                          collapse_precursors=True, first_view=(("library", "rna"),)),
                   encoding="utf-8")
    print(f"wrote {OUT}")
