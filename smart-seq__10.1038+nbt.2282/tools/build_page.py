#!/usr/bin/env python3
import sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import chem
from chem import protocol_graph
from batch_page import render
OUT=HERE.parent/'smart-seq.html'
if __name__ == "__main__":
    page = render(
        chem, compact_first_view=True, link_readout=True,
        first_view=(("indexed", "first"),),
    )
    OUT.write_text(page, encoding="utf-8")
    print(f"wrote {OUT}")
