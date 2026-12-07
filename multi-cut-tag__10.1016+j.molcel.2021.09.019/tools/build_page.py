#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem
from batch_page import render
OUT=H.parent/"multi-cut-tag.html"
if __name__ == "__main__":
    OUT.write_text(render(chem, compact_first_view=True, link_readout=True,
                          collapse_precursors=True,
                          first_view=(("bulk_sequencing_library", "bulk_branch"),
                                      ("single_cell_library", "single_cell_branch"))),
                   encoding="utf-8")
    print(f"wrote {OUT}")
