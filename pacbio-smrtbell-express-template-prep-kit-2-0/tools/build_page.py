#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import smrtbell2 as M
from batch_page import render
OUT=H.parent/"smrtbell-express-2-0.html"
if __name__ == "__main__":
    OUT.write_text(render(M, compact_first_view=True, link_readout=True,
                          collapse_precursors=True, first_view=(("bound", "tailed"),)),
                   encoding="utf-8")
    print(f"wrote {OUT}")
