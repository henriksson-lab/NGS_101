#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import epidamid as P
from batch_page import render
OUT=H.parent/"epidamid.html"
if __name__ == "__main__":
    first_view = (("adapter_ligated", "dpni_fragments"), ("library", "damid_ss_cdna"))
    OUT.write_text(render(P, compact_first_view=True, link_readout=True, first_view=first_view),
                   encoding="utf-8")
    print(f"wrote {OUT}")
