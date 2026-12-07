#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
from batch_page import render
import sherry
OUT=H.parent/"sherry.html"
if __name__ == "__main__":
    OUT.write_text(render(sherry, compact_first_view=True, link_readout=True,
                          collapse_precursors=True, first_view=(("library", "rna"),)),
                   encoding="utf-8")
    print(f"wrote {OUT}")
