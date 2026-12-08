#!/usr/bin/env python3
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import render

OUT = HERE.parent / "cropseq-multi.html"


if __name__ == "__main__":
    OUT.write_text(render(chem, compact_first_view=True, readout_first=True, first_view=(
        ('direct_gex_library', 'direct_gex_fraction'),
        ('direct_library', 'direct_sgrna_amplicon'),
    )), encoding="utf-8")
    print(f"wrote {OUT}")
