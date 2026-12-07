#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import scget_seq as P
from batch_page import render
OUT=H.parent/"scget-seq.html"
if __name__ == "__main__":
    OUT.write_text(render(P, compact_first_view=True, link_readout=True,
                          collapse_precursors=True,
                          first_view=(("library", "modality_tagged_fragments"),)),
                   encoding="utf-8")
    print(f"wrote {OUT}")
