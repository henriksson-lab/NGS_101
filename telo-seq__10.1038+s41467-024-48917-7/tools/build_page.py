#!/usr/bin/env python3
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import teloseq as M
from telomere_page import render_page
OUT=HERE.parent/"telo-seq.html"
protocol_graph=M.protocol_graph

def render():
    return render_page(title=M.TITLE,notes="01_telo-seq.html",citation_html=M.SOURCE,panels=M.panels(),
        entry="telomere-side motor-loaded ONT adapter ---> C-rich strand read telomere-outward; no sequencing primer",
        caveat=M.DISCREPANCY+" INFERRED — the AMII tip is derived from the printed S1 extension and the pairing shown in Figure 1A. The full commercial adapter and historical SQK-NBD111 ligation mix remain unresolved.",
        graph=protocol_graph(),oligos=M.oligos())
def main(): OUT.write_text(render(),encoding="utf-8"); print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
if __name__=="__main__": main()
