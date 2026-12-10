#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import eccite_seq as M
from multimodal_page import render
OUT=H.parent/"eccite-seq.html"
if __name__ == "__main__":
    first_view = (("adt_raw", "adt_aliquot"), ("hto_raw", "hto_aliquot"))
    OUT.write_text(render(M, compact_first_view=True, readout_first=True,
                          first_view=first_view), encoding="utf-8")
    print(f"wrote {OUT}")
