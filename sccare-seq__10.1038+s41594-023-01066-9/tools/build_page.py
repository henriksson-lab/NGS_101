#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import sccare_seq as M
from multimodal_page import render
OUT=H.parent/"sccare-seq.html"
if __name__ == "__main__":
    OUT.write_text(render(M, compact_first_view=True,
                          first_view=(("dna_loading_stock", "dna_branch"),
                                      ("rna_loading_stock", "rna_branch"))),
                   encoding="utf-8")
    print(f"wrote {OUT}")
