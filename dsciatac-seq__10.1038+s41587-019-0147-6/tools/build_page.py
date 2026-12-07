#!/usr/bin/env python3
"""Build dsciATAC-seq from the retained first-round indexed cells."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
SHARED = HERE.parents[1] / "dscatac-seq__10.1038+s41587-019-0147-6" / "tools"
sys.path.insert(0, str(SHARED))

from dsciatac_graph import protocol_graph
import dscatac as D
import seqprimers as sp
from chemdraw import oligo, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "dsciatac-seq.html"


def render() -> str:
    graph = protocol_graph()
    terminal, = graph.sequencing
    plan = graph.sequencing[terminal]
    rows = (
        sp.read_spec("Read 1", plan.read_lengths["Read 1"],
                     "Bead barcode, Tn5 barcode and genomic DNA", "extract_then_include"),
        sp.read_spec("Index 1 (i7)", plan.read_lengths["Index 1 (i7)"],
                     "Sample index", "demultiplex"),
        sp.read_spec("Read 2", plan.read_lengths["Read 2"],
                     "Genomic DNA from the s7 end", "include"),
    )
    return assemble_page(graph, (
        head("dsciATAC-seq library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>dsciATAC-seq — droplet-barcoded single-cell ATAC-seq</h1>',
        info('Defining source: <a href="https://doi.org/10.1038/s41587-019-0147-6">'
             'Lareau et al., Nature Biotechnology (2019)</a>.'),
        '<p><a href="#sequencing-readout">Sequencing readout</a> · '
        '<a href="01_dsciatac-seq.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(rows, plan.limitation),
        '<p>The guide identifies custom Read 1 primer 16005986. Its bases and the '
        '5′ bead linker remain unassigned. The publication-era guide and reagent insert '
        'remain unavailable.</p>',
        '<h2>Library preparation</h2>',
        '<p>The opening stock contains intact cells pooled and washed after well-specific '
        'tagmentation. That earlier reaction installs the inline Tn5 barcode. Droplet '
        'PCR adds the separate bead barcode. The initial gap fill remains inferred.</p>',
        protocol_graph_panels(graph, first_view=((terminal, "pooled_cells"),)),
        '<details><summary>Full oligo orders and supporting primer views</summary>',
        '<seq>',
        oligo("Barcoded Tn5 Read 1 adapter", D.tn5_r1("dsciATAC-seq")),
        oligo("Published 3′ portion of bead oligo", D.bead_published_segments()),
        '</seq>', AnnotationSlot.AFTER_WORKFLOW, '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
