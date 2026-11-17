#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem


OUT = HERE.parent / "mnet-seq.html"
OUT.write_text(chem.render_page(),encoding='utf-8')
print(f'wrote {OUT}')
