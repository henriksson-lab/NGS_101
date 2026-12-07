#!/usr/bin/env python3
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import mars_graph as model
from batch_page import render
OUT = HERE.parent / "mars-seq.html"
if __name__ == "__main__":
    OUT.write_text(render(model, compact_first_view=True, link_readout=True,
                          first_view=(("retained_library", "first_cleanup_out"),)),
                   encoding="utf-8")
    print(f"wrote {OUT}")
