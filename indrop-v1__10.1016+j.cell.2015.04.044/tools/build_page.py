#!/usr/bin/env python3
from pathlib import Path
from page_parts import bead_oligos, bead_steps, final_panel, library_oligos, sequencing
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page
import indrop
OUT = Path(__file__).resolve().parents[1] / "indrop-v1.html"
SOURCE_OLIGO_EXCEPTIONS = {
    "pcr_forward": "Cell 2015 Supplemental Information Table S5 wraps PCR enrichment primer 1 "
                   "across its 'primers:' row label (…CCCTA / primers: / CACGA), so the text "
                   "twin never holds it contiguously; selftest.py rejoins the two printed "
                   "lines and compares the whole primer.",
}


def protocol_graph():
    return indrop.protocol_graph(indrop.V1)


def render() -> str:
    graph = protocol_graph()
    plan = graph.sequencing["illumina_library_stock"]
    readout, primer_details = sequencing(plan)
    return assemble_page(graph, (
        head("inDrop v1 library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>inDrop v1 &mdash; droplet barcoding with photo-released primers</h1>',
        info('Defining source: <a href="https://doi.org/10.1016/j.cell.2015.04.044">'
             'Klein et al., <i>Cell</i> (2015)</a>.'),
        '<p><a href="01_indrop.html">Research notes</a></p>',
        AnnotationSlot.INTRO, readout, final_panel(indrop.V1),
        '<h2>From the droplet barcode to the P5/P7 library</h2>',
        '<p>The released bead primer adds two cell barcode blocks, the UMI and a '
        'T7 promoter. Double-stranded cDNA supplies the template for antisense RNA. '
        'In the v1 route, the blocked RLO provides a site for the second RT primer '
        'on a retained aRNA fragment. Enrichment PCR completes the library.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("barcoded_cdna", "productive_droplets"),
                        ("t7_templates", "purified_cdna"),
                        ("arna", "double_strand_spri_recovered"),
                        ("second_cdna", "dephosphorylated_arna"),
                        ("library", "initialized_library_duplex")),
        ),
        primer_details,
        '<details><summary>Bead synthesis, reagent orders and version boundaries</summary>',
        info('The 2015 Table S5 model shows ten positions for barcode 1. The 2017 v2 '
             'plate sheet instead gives 8–11 bases. Its intermediate bead-QC band is '
             'listed as both 101 and 102 nt, and does not establish a v1 length. '
             'The v1 supplement describes local changes to the cited CEL-Seq/MARS-seq '
             'library-preparation workflow, including ExoI with HinFI, SPRI recovery, '
             'SAP before ligation and no post-IVT DNase.'),
        bead_oligos(indrop.V1), library_oligos(indrop.V1), bead_steps(indrop.V1),
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")

