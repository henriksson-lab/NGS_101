#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import nextera_mate_pair as M
from batch_page import render
OUT=H.parent/"nextera-mate-pair.html"
if __name__ == "__main__":
    OUT.write_text(render(M, compact_first_view=True, link_readout=True,
                          first_view=(("normalized_library", "circles"),)),
                   encoding="utf-8")
    print(f"wrote {OUT}")
