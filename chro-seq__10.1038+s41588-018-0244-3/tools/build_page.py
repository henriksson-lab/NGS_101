#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem
from batch_page import render
OUT=H.parent/"chro-seq.html"
if __name__ == "__main__":
    OUT.write_text(render(chem.SPEC, compact_first_view=True, link_readout=True,
                          collapse_precursors=True,
                          first_view=(("jurkat_submitted_library", "first_rna"),)),
                   encoding="utf-8")
    print(f"wrote {OUT}")
