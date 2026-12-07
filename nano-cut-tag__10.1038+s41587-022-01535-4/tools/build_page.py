#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import nano_cut_tag as P
from batch_page import render
OUT=H.parent/"nano-cut-tag.html"
if __name__ == "__main__":
    page = render(
        P, compact_first_view=True, link_readout=True,
        first_view=(("size_selection_eluate", "mea_tagged"),),
    )
    OUT.write_text(page, encoding="utf-8")
    print(f"wrote {OUT}")
