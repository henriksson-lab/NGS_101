#!/usr/bin/env python3
"""Build dsciATAC-seq from the retained first-round indexed cells."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
SHARED = HERE.parents[1] / "dscatac-seq__10.1038+s41587-019-0147-6" / "tools"
sys.path.insert(0, str(SHARED))

from dsciatac_graph import protocol_graph
import dscatac as D
from chemdraw import oligo, protocol_graph_panels
from page import head, info
from page_parts import sample_index_evidence
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, assemble_page

OUT = HERE.parent / "dsciatac-seq.html"
PCR_PRIMER_EXCEPTIONS = D.PCR_PRIMER_EXCEPTIONS


def render() -> str:
    graph = protocol_graph()
    return assemble_page(graph, (
        head("dsciATAC-seq library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>dsciATAC-seq — droplet-barcoded single-cell ATAC-seq</h1>',
        info('Defining source: <a href="https://doi.org/10.1038/s41587-019-0147-6">'
             'Lareau et al., Nature Biotechnology (2019)</a>.'),
        '<p><a href="#sequencing-readout">Sequencing readout</a> · '
        '<a href="01_dsciatac-seq.html">Research notes</a></p>',
        '<h2>How the reads are built</h2>',
        '<p>Well-specific tagmentation installs the inline Tn5 barcode next to accessible '
        'genomic DNA. Indexed cells are pooled, then bead priming in droplets adds the '
        'second barcode. The two barcodes together identify a cell. Droplet PCR also '
        'installs the separate sample index. The earlier gap fill remains inferred.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("tagmented_cells", "nuclei"),
                        ("droplet_amplicons", "released_droplets"),
                        ("amplified_library", "cleaned_amplicons")),
        ),
        SequencingReadout(
            "loaded_library",
            caption="Candidate N7-indexed library with the AAAGAA Tn5 barcode and compatible Read 1, Read 2 and i7 contacts",
            after_html=sample_index_evidence("dsciATAC-seq"),
        ).render(graph),
        '<details><summary>Full oligo orders and supporting primer views</summary>',
        '<seq>',
        oligo("Barcoded Tn5 Read 1 adapter", D.tn5_r1("dsciATAC-seq")),
        oligo("Published 3′ portion of bead oligo", D.bead_published_segments()),
        '</seq>', AnnotationSlot.AFTER_WORKFLOW, '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
