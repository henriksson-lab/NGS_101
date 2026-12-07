#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path.insert(0,str(H.parents[1]/"lib"))
from batch_page import render
import chem
OUT=H.parent/"chil-seq.html"


if __name__ == "__main__":
    page = render(
        chem.SPEC, compact_first_view=True, link_readout=True,
        first_view=(
            ('library_selected', 'transcription_ready'),
        ),
    )
    OUT.write_text(page, encoding="utf-8")
    print(f"wrote {OUT}")
