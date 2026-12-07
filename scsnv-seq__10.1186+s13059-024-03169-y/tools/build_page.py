#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem
from multimodal_page import render
OUT=H.parent/"scsnv-seq.html"
if __name__ == "__main__":
    OUT.write_text(render(
        chem, compact_first_view=True,
        first_view=(("rna_final_cleanup_retained", "large"),),
    ), encoding="utf-8")
    print(f"wrote {OUT}")
