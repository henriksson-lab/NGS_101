#!/usr/bin/env python3
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import chem as M
from batch_page import render
OUT=HERE.parent / "saferseqs.html"
if __name__ == "__main__":
    OUT.write_text(render(M, compact_first_view=True, link_readout=True,
                          first_view=(("crick_library", "crick_template"),
                                      ("watson_library", "watson_template"))),
                   encoding="utf-8")
    print(f"wrote {OUT}")
