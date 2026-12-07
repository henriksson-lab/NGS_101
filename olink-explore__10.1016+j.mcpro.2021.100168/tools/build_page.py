#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
from batch_page import render
import olink_explore

OUT = HERE.parent / "olink-explore.html"

if __name__ == "__main__":
    OUT.write_text(render(
        olink_explore, compact_first_view=True, link_readout=True,
        collapse_precursors=True,
        first_view=(("purified_library", "bound_pair"),),
    ), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
