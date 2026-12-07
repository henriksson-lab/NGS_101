#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import pro_cap as chem
from batch_page import render

OUT = HERE.parent / "pro-cap.html"
OUT.write_text(render(chem, compact_first_view=True, link_readout=True,
                      first_view=(("purified_library", "enriched_three_prime_ligated_rna"),)),
               encoding="utf-8")
print(f"wrote {OUT}")
