#!/usr/bin/env python3
"""Build the MGI circularization and downstream sequencing schematic."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import dnbseq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations

OUT = HERE.parent / "dnbseq.html"


def render() -> str:
    graph = M.protocol_graph()
    nanoball = graph.materials["dna_nanoball"]
    circles = workflow_from_protocol_graph(
        graph, "clean_circle", omit_unchanged=frozenset({"stop_digestion"}),
    )
    rolling_circle = workflow_from_protocol_graph(
        graph, nanoball.id, stop_steps=frozenset({"allocate_circle_qc"}),
    )
    return "\n".join((
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        '<p>A DNA nanoball carries tandem copies of one library circle. Read 1 measures '
        'the insert. In paired-end sequencing a second-strand template gives access to '
        'its opposite end. Two separate barcode regions identify the sample.</p>',
        panel(nanoball.state.rows(), cls="long", caption="INFERRED — One complementary repeat in the nanoball. Adapter motifs flank the insert. The two barcode regions recur in every repeat."),
        sp.read_spec_table(M.READ_SPECS, "The instrument and run determine which reads are acquired and their cycle counts."),
        '<p>The example uses the MGIEasy UDB/UMI family. The selected circle strand, '
        'its terminal bases, the splint register and the exact sequencing-primer sites '
        'remain open.</p>',
        '<h2>From indexed duplex to purified circle</h2>',
        workflow_panel(circles, cls="long", caption="MGIEasy circularization kit. The recovered single-stranded circle is the kit endpoint."),
        '<h2>From purified circle to DNA nanoball</h2>',
        workflow_panel(rolling_circle, cls="long", caption="Downstream DNBSEQ preparation copies the retained circle for patterned-array sequencing."),
        '<details><summary>Full preparation, cleanup and material outcomes</summary>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True),
        '</details>',
        '<details><summary>Splint contact and kit boundaries</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '<details><summary>Adapter motifs and source manuals</summary>',
        info(M.SOURCE), f'<p>{M.PLATFORM_SOURCE}</p>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        '</details>', '</div>',
    ))

if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
