#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import probac_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "probac-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["library"]
    library = plan.library
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The 119-base Read 1 traverses the bead cell identifier, bead UMI and '
        'probe-derived sequence. Counting uses the probe UMI in place of the bead UMI. '
        'Index 1 supplies the eight-base sample index. The illustrated Read 2 site '
        'is a library feature. The run acquires only Read 1 and Index 1.</p>',
        panel(duplex_rows(library, label="probe-counting library"), cls="long", caption=M.FINAL_CAPTION),
        '<p>The published text and supplementary orders differ on probe-handle details. '
        'The source comparison below records those differences.</p>',
        '<h2>From the recovered probe library to indexed reads</h2>',
        '<p>The retained DNA carries the bead-linked cell identity and the independent '
        'probe identity before the final sample-index addition.</p>',
        workflow_panel(workflow_from_protocol_graph(graph, "library", stop_steps={"gem_pcr"}),
                       cls="long"),
        '<details><summary>Read assignments, primer sites and acquisition settings</summary>',
        AnnotationSlot.SEQUENCING,
        sp.section(library, plan.primers, intro=M.SEQUENCING_INTRO, required_roles=plan.acquired_roles,
                   read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                   unassigned_roles=plan.unassigned_roles, read_length_basis=plan.read_length_basis),
        '</details>',
        '<details><summary>Source differences and reference oligos</summary>',
        info(M.CAVEAT), AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW,
        *oligo_rows(M.oligos()), '</details>',
        '<details><summary>Complete preparation and supporting molecular views</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), AnnotationSlot.AFTER_WORKFLOW,
        '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
