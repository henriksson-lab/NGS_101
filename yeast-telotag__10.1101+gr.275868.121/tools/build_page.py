#!/usr/bin/env python3
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import telotag as M
from telomere_page import render_page
OUT=HERE.parent/"yeast-telotag.html"
SOURCE=M.SOURCE
TITLE=M.TITLE
protocol_graph=M.protocol_graph

def render():
    source=SOURCE
    title=TITLE
    return render_page(title=title,notes="01_yeast-telotag.html",citation_html=source,panels=[],entry="Tagged native DNA enters through the ONT motor. Barcode calling and telomere selection take place after sequencing.",caveat="Source discrepancies: the final Methods (Sholes et al. 2022, TeloTag addition, JATS line 189) point to Supplemental Table S6 for the five TeloTag primers, but S6 lists plasmids (supplement PDF lines 711–729); Supplemental Table S5 (primer rows, lines 679–709) prints the five sequences. The model uses S5 because it contains the named primers; the table-number error is unexplained. INFERRED — the poly(A) drawing shows the first Table S5 primer's 35-base pairing extent. Complete tail lengths and chromosome-specific bases remain unassigned. INFERRED — the archived ONT workflow supports the representative end-prepared dA geometry. The exact study kit revision, barcode assignment and motor assembly remain open. TdT can tail any accessible 3′ end; telomere and TeloTag reads are selected computationally after sequencing, not separated physically.",graph=protocol_graph(),oligos=M.oligos(),first_view=(("sequencing_library", "sealed"),),
                       opening="The opening chromosome end carries the internal TeloTag interval. The full preparation shows how the TeloTag primer anneals to the TdT-added poly(A) tail, extends and is nick-sealed.")
def main(): OUT.write_text(render(),encoding="utf-8"); print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
if __name__=="__main__": main()
