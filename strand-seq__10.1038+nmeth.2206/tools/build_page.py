#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import strand_seq as M
from batch_page import render
OUT = H.parent / "strand-seq.html"
if __name__ == "__main__":
    page = render(
        M, compact_first_view=True, link_readout=True,
        first_view=(("size_selected_pool", "replicated"),),
    )
    OUT.write_text(page, encoding="utf-8")
    print(f"wrote {OUT}")
