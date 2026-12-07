#!/usr/bin/env python3
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import cut_tag as M
from batch_page import render
OUT=HERE.parent / "cut-tag.html"
if __name__ == "__main__":
    OUT.write_text(render(M, compact_first_view=True, link_readout=True,
                          collapse_precursors=True, first_view=(("retained_indexed_library", "recovered_dna"),)),
                   encoding="utf-8")
    print(f"wrote {OUT}")
