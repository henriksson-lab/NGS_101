#!/usr/bin/env python3
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
from batch_page import render
import repli_g_single_cell as protocol

OUT = HERE.parent / "repli-g-single-cell.html"

if __name__ == "__main__":
    OUT.write_text(render(protocol, compact_first_view=True, link_readout=True,
                          collapse_precursors=True,
                          first_view=(("library", "library_input"),)), encoding="utf-8")
    print(f"wrote {OUT}")
