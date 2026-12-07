#!/usr/bin/env python3
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import render
OUT = HERE.parent / "phospho-seq.html"
if __name__ == "__main__":
    OUT.write_text(render(chem, compact_first_view=True, link_readout=True,
                          collapse_precursors=True, first_view=(("atac_library", "barcoded_products"),
                                      ("tsa_library", "tag_input"),
                                      ("tsb_library", "tag_input"))),
                   encoding="utf-8")
    print(f"wrote {OUT}")
