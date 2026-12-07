#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/'lib')]
import chem
from batch_page import render
OUT=H.parent/'target-seq.html'


if __name__ == "__main__":
    page = render(
        chem, compact_first_view=True, link_readout=True,
        first_view=(
            ('tx_final_cleanup_retained', 'preamp_material'),
            ('geno_cleanup_retained', 'preamp_material'),
        ),
    )
    OUT.write_text(page, encoding="utf-8")
    print(f"wrote {OUT}")
