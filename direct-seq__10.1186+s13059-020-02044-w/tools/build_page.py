#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import direct_seq as P
from multimodal_page import render
OUT=H.parent/"direct-seq.html"
if __name__ == "__main__":
    page = render(
        P,
        compact_first_view=True,
        readout_first=True,
        first_view=(("rna_library", "rna_branch"),),
    )
    page = page.replace('<h2 id="sequencing-library-1">',
                        '<span id="host-expression-readout"></span>\n'
                        '<h2 id="sequencing-library-1">', 1)
    OUT.write_text(page, encoding="utf-8")
    print(f"wrote {OUT}")
