#!/usr/bin/env python3
"""Build the Olink Explore inline-protein-barcode readout page."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import olink_explore as M
import seqprimers as sp
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations

OUT = HERE.parent / "olink-explore.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["loaded_library"]
    topology = "\n".join(f'<h3>{title}</h3>{markup}' for title, markup in M.TOPOLOGY_PANELS)
    return "\n".join((
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<p>Olink Explore counts DNA reporters formed by two probes binding '
        'a target protein. The paired assay barcodes identify the protein.</p>',
        '<section id="sequencing-readout"><h2>Sequencing readout</h2>',
        '<p>The NovaSeq run reads both assay barcodes and the sample index in '
        'one 66-cycle Read 1. The index is inline with the assay barcode pair.</p>',
        sp.diagram(plan.library, plan.primers,
                   'INFERRED — standard Illumina linker and Read 1 site on the '
                   'representative 148-bp construct. The patent supplies P5 and P7 '
                   'portions. The exact assay and sample-index sequences and their '
                   'cycle positions remain open.'),
        sp.read_spec_table(M.READ_SPECS, sp.PARTIAL_GEOMETRY_NOTE),
        '</section>', '<h2>Retained molecular route</h2>',
        '<p>Co-binding places the two probe arms close enough to hybridize. '
        'Polymerase copies across the contact, bringing both assay barcodes into '
        'one reporter. PCR1 amplifies that reporter. PCR2 preserves the pair and '
        'adds the inline sample index and P7 end.</p>',
        '<p>The article calls the common PCR1 primer complementary to P5, while '
        'the worked patent example places P5 in that primer. The displayed route '
        'uses the patent’s P5 orientation: the primer starts with the patent’s '
        '20-nt P5 portion, and its continuation through the Read 1 site is inferred '
        'from Illumina’s standard P5 PCR primer. Olink does not publish the reverse '
        'primers beyond the 24-nt P7 portion.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("bound_pair", "bound_forward"),
                                          ("preamp", "bound_pair"),
                                          ("library", "diluted_preamp"))),
        '<details><summary>Separate proximity reference and primer evidence</summary>',
        topology, info(M.CAVEAT),
        render_annotations(graph, AnnotationSlot.INTRO, collapse_detail_views=True),
        handoff_section(graph), '</details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
