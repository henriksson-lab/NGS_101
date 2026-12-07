#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import ribo_seq as M
from batch_page import render
from seqprimers import diagram

OUT=H.parent/"ribo-seq.html"

if __name__ == "__main__":
    conditional_diagram = diagram(
        M.FINAL_LIBRARY, (M.ALTERNATE_READ_PRIMER,),
        caption="INFERRED — the alternate supplement order matches the representative library. The loaded primer remains unresolved.",
    )
    supporting = ("<details><summary>Alternate printed sequencing primer on the library</summary>"
                  + conditional_diagram + "</details>")
    OUT.write_text(render(M, compact_first_view=True, link_readout=True,
                          collapse_precursors=True, supporting_sections=(supporting,)),
                   encoding="utf-8")
    print(f"wrote {OUT}")
