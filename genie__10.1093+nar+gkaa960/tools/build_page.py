#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from batch_page import render

OUT = HERE.parent / "genie.html"


def render_page() -> str:
    return render(chem, compact_first_view=True, readout_first=True, first_view=(
        ('cdna_library', 'cdna_amplicon'),
        ('gdna_library', 'gdna_amplicon'),
    ))


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
