#!/usr/bin/env python3
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import render
OUT = HERE.parent / "mim-trnaseq.html"
OUT.write_text(render(chem, compact_first_view=True, link_readout=True,
                      first_view=(("loaded_library", "clean_trna"),)), encoding="utf-8")
print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
