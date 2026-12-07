#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path.insert(0,str(H.parents[1]/"lib"))
from batch_page import render
import chem
OUT=H.parent/"ligr-seq.html"
if __name__ == "__main__":
    OUT.write_text(render(chem.SPEC, compact_first_view=True, link_readout=True,
                          first_view=(("page_library", "rna_in_ts_buffer"),)),
                   encoding="utf-8")
    print(f"wrote {OUT}")
