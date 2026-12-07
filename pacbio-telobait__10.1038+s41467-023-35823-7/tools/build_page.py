#!/usr/bin/env python3
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import telobait as M
from telomere_page import render_page
OUT=HERE.parent/"pacbio-telobait.html"
CAVEAT=("The Express 2.0 handoff follows PacBio guide 101-853-100 v05 as a reference. "
        "It digests single-stranded overhangs before damage repair and dA-tailing. "
        "Tham et al. names the kit without identifying the guide revision or specifying "
        "the fate of the EcoRI overhang in its libraries. The hairpin body and primer "
        "site are represented as unknown. See the discrepancy notice for capture and gap-fill order.")
def render():
    graph=M.protocol_graph()
    return render_page(title="PacBio telobait HiFi sequencing",notes="01_pacbio-telobait.html",
                     citation_html='Tham et al. 2023, <a href="https://doi.org/10.1038/s41467-023-35823-7">doi:10.1038/s41467-023-35823-7</a>. '
                                   f'<a href="{M.KIT_GUIDE}">PacBio Express 2.0 guide 101-853-100 v05</a>.',
                     panels=[],caveat=CAVEAT,
                     entry="HiFi consensus across the enriched insert, including subtelomeric DNA, telomeric repeats and the capture-oligo marker.",
                     graph=graph, first_view=(("library", "tagged_telomeres"),),
                     opening="A primer in the SMRTbell hairpin supports repeated polymerase "
                             "passes. Telomap finds the capture-oligo marker in either read "
                             "orientation and uses the associated barcode to demultiplex samples.")
def main(): OUT.write_text(render(),encoding="utf-8"); print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
if __name__=="__main__": main()
