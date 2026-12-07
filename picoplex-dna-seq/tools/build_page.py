#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import picoplex_dna_seq as protocol
from batch_page import render

OUT = HERE.parent / "picoplex-dna-seq.html"

if __name__ == "__main__":
    OUT.write_text(render(protocol, compact_first_view=True), encoding="utf-8")
    print(f"wrote {OUT}")
