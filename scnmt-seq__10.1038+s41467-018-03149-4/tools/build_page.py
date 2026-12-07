#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import scnmt_seq as M
from multimodal_page import render

OUT = HERE.parent / "scnmt-seq.html"

if __name__ == "__main__":
    OUT.write_text(render(M, compact_first_view=True), encoding="utf-8")
    print(f"wrote {OUT}")
