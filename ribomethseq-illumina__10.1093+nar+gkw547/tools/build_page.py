#!/usr/bin/env python3
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import render
OUT = HERE.parent / "ribomethseq.html"
support = '<details><summary>Earlier Ion Torrent implementation</summary><p>' + chem.ION_REFERENCE + '</p></details>'
OUT.write_text(render(chem, compact_first_view=True, link_readout=True,
                      supporting_sections=(support,)), encoding="utf-8")
print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
