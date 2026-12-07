#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SHARED = HERE.parents[1] / "sci-atac-seq__10.1126+science.aab1601" / "tools"
sys.path.insert(0, str(SHARED))
from page_parts import render_page
import sciatac
from sci3_graph import CAVEAT, final_library, key_oligos, protocol_graph

OUT = HERE.parent / "sci-atac-seq3.html"

# Production NovaSeq cycle mask from the defining article's Methods.
READ_ROWS = [
    ("Read 1", "51 cycles", "genomic insert"),
    ("Index 1", "10 + 15 dark + 10 cycles", "N7 + i7"),
    ("Index 2", "10 + 15 dark + 10 cycles", "N5 + i5"),
    ("Read 2", "51 cycles", "genomic insert"),
]
if __name__ == "__main__":
    render_page(sciatac.SCI3, OUT, graph_factory=protocol_graph,
                oligo_html=key_oligos(), caveat=CAVEAT, final_library=final_library(),
                read_rows=READ_ROWS)

