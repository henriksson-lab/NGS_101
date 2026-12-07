#!/usr/bin/env python3
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import nanopore_ligation as M
from batch_page import render
OUT = HERE.parent / "nanopore-ligation-v14.html"
if __name__ == "__main__":
    OUT.write_text(render(M, compact_first_view=True, link_readout=True,
                          collapse_precursors=True, first_view=(("library_clean", "tailed_clean"),)),
                   encoding="utf-8")
    print(f"wrote {OUT}")
