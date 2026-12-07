#!/usr/bin/env python3
from pathlib import Path

from chem import S, protocol_graph
from chemdraw import panel, protocol_graph_panels
from page import head, info
from page_parts import oligos
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page
import seqprimers as sp

OUT = Path(__file__).resolve().parents[1] / "strt-c1.html"

if __name__ == "__main__":
    graph = protocol_graph()
    (terminal, plan), = graph.sequencing.items()
    released = graph.materials[terminal].state
    introduction = (
        '<div class="wrap" data-protocol-complete="true">'
        '<h1>STRT-C1 — 5′-end single-cell RNA sequencing</h1>'
        '<p class="research-notes"><a href="01_strt-c1.html">Research notes</a></p>'
        + info('Defining source <a href="https://doi.org/10.1038/nmeth.2772">Islam et al., Nature Methods</a>.')
        + '<div class="caveat">The fragment diagrams show the reconstructed transcript-5′ member of each mixture. '
          'Online Methods describes the selection and release operations and identifies the released library as single-stranded.</div>'
    )
    read_layout = (
        '<h2>Sequencing readout</h2>'
        + sp.read_spec_table([
            sp.read_spec("Read 1", plan.read_lengths["Read 1"],
                         "5-nt UMI, GGG and transcript 5′ sequence", plan.read_uses["Read 1"]),
            sp.read_spec("Index 1 (i7)", plan.read_lengths["Index 1 (i7)"],
                         "Chamber-specific transposase index", plan.read_uses["Index 1 (i7)"]),
        ], "These settings apply to the direct 187ss acquisition. The comparison aliquot 187ds was amplified separately.")
        + panel(released.rows(), caption="Released single-stranded library presented to HiSeq.")
        + '<details><summary>Primer positions on the sequence reference</summary>'
        + sp.diagram(plan.library, plan.primers,
                     caption="Reference orientation for the Read 1 and index primer positions.")
        + '</details>'
    )
    OUT.write_text(assemble_page(graph, [
        head("STRT-C1 library chemistry"), introduction, AnnotationSlot.INTRO,
        read_layout, AnnotationSlot.SEQUENCING,
        "<h2>From amplified cDNA to the single-stranded library</h2>",
        info("The template-switch oligo introduces the UMI. Biotinylated preamplification "
             "primers label the cDNA ends. The tagmentation shown here adds the chamber index."),
        protocol_graph_panels(graph, first_view=((terminal, "amplified_cdna"),)),
        AnnotationSlot.AFTER_WORKFLOW,
        '<details><summary>Oligo orders</summary>' + oligos(S.C1) + '</details></div>',
    ]), encoding="utf-8")
