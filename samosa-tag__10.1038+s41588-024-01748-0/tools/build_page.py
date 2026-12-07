#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import samosa_tag as M
from batch_page import render
OUT=H.parent/"samosa-tag.html"
if __name__ == "__main__":
    OUT.write_text(render(M, compact_first_view=True, link_readout=True,
                          first_view=(("final_spri_retained", "tagged"),),
                          supporting_sections=(M.HAIRPIN_REFERENCE,)),
                   encoding="utf-8")
    print(f"wrote {OUT}")
