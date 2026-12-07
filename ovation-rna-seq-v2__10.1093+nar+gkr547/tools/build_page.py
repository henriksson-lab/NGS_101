#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import ovation_rna_seq_v2 as protocol
from batch_page import render

OUT = HERE.parent / "ovation-rna-seq-v2.html"

if __name__ == "__main__":
    page = render(
        protocol, compact_first_view=True, link_readout=True,
        first_view=(("library", "rna"),),
    )
    OUT.write_text(page, encoding="utf-8")
    print(f"wrote {OUT}")
