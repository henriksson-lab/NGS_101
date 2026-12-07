#!/usr/bin/env python3
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
from batch_page import render
import chem
OUT = HERE.parent / "botseqs.html"
if __name__ == "__main__":
    OUT.write_text(render(chem, compact_first_view=True, link_readout=True,
                          first_view=(("sequencing_library", "adapted_pool"),
                                      ("wgs_library", "reference_aliquot"))),
                   encoding="utf-8")
    print(f"wrote {OUT}")
