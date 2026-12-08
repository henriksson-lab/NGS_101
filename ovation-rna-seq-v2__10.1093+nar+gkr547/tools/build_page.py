#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import ovation_rna_seq_v2 as protocol
import seqprimers as sp
from chemdraw import panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations

OUT = HERE.parent / "ovation-rna-seq-v2.html"

def render() -> str:
    graph = protocol.protocol_graph()
    library = graph.materials["library"]
    route = workflow_from_protocol_graph(
        graph, library.id, omit_unchanged=frozenset({
            "purify_duplex", "release_spia_template", "recover_spia_cdna", "purify_ligation",
        }),
    )
    return "\n".join([
        head(protocol.TITLE),
        '<div class="wrap" data-protocol-complete="true">',
        '<h1>Ovation RNA-Seq V2 &mdash; whole-transcriptome cDNA</h1>',
        info(protocol.SOURCE),
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table(protocol.READ_SPECS,
                           "The eight-mouse Genome Analyzer IIx comparison reports paired 50-base reads."),
        panel(library.state.rows(), cls="long",
              caption="INFERRED — adapter-bearing cDNA for the study’s sheared branch"),
        '<p class="caveat">The exact entry sites, barcode position and index acquisition '
        'remain open. The shearing comparison reports a separate preparation and gives '
        'no branch-specific read lengths.</p>',
        '<h2>How the library is built</h2>',
        '<p>Ribo-SPIA makes cDNA copies by strand displacement. The selected sheared '
        'fragments gain sequencing adapters before library PCR.</p>',
        render_annotations(graph, AnnotationSlot.INTRO),
        workflow_panel(route, caption="Total RNA to the adapter-bearing library"),
        '<details><summary>cDNA recovery, amplification and library pooling</summary>',
        protocol_graph_panels(graph),
        '</details>',
        '<details><summary>Adapter contact references and alternate starting fractions</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '<p><a href="01_ovation-rna-seq-v2.html">Research notes</a></p>',
        '</details>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
