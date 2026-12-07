#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import partial_udg as M
from batch_page import render
OUT=H.parent/"partial-udg-ds-adna.html"
if __name__ == "__main__":
    OUT.write_text(render(M, compact_first_view=True, link_readout=True,
                          first_view=(("library", "treated"),)), encoding="utf-8")
    print(f"wrote {OUT}")
