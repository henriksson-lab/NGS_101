#!/usr/bin/env python3
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import scrrbs
from batch_page import render
OUT=HERE.parent/"scrrbs.html"
if __name__=="__main__":
    OUT.write_text(render(scrrbs, compact_first_view=True, link_readout=True,
                          first_view=(("qc_released_library", "mspi_fragments"),)),encoding="utf-8")
    print(f"wrote {OUT}")
