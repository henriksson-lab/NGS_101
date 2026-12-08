#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import lenticrispr_v2 as P
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "lenticrispr-v2-screening.html"


def render() -> str:
    graph = P.protocol_graph()
    replicate = graph.materials["qc_library_1"]
    plan = graph.sequencing[replicate.id]
    return assemble_page(graph, (
        head(P.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{P.TITLE}</h1>', info(P.SOURCE),
        f'<p class="research-notes"><a href="{P.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The plasmid-pool validation measures guide representation and '
        'compares two technical PCR replicates. The barcodes identify those '
        'replicates. MiSeq used a 150-cycle kit. The distribution of cycles '
        'among read and index roles remains unassigned.</p>',
        panel(replicate.state.rows(), cls="long", caption="Representative barcoded validation library"),
        '<h2>From the recovered plasmid aliquot to its validation library</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, replicate.id, stop_steps={"split_qc"}), cls="long"),
        '<details><summary>Readout scope, sequencing settings and control</summary>',
        AnnotationSlot.SEQUENCING, info(P.SEQUENCING_ENDING), info(plan.limitation),
        sp.unresolved_read_content_table(None, "the exact sequencing-primer site is not represented"),
        '</details>',
        '<details><summary>Historical preparation, second validation replicate and references</summary>',
        info(P.CAVEAT), AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW,
        *oligo_rows(P.oligos()), protocol_graph_panels(graph, collapse_precursors=True),
        AnnotationSlot.AFTER_WORKFLOW,
        *(panel(duplex_rows(state, unpaired=tuple(part.name + "'" for part in state if part.is_role_token())),
                caption=caption) for _, state, caption in P.EXTRA_MOLECULAR_STATES),
        '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
