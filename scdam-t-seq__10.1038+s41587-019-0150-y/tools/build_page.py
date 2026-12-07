#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from multimodal_page import render

OUT = HERE.parent / "scdam-t-seq.html"

if __name__ == "__main__":
    OUT.write_text(render(chem, compact_first_view=True,
                          first_view=(("indexed", "cdna"),)),
                   encoding="utf-8")
    print(f"wrote {OUT}")
