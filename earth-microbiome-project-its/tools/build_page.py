#!/usr/bin/env python3
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import emp_its as M
import seqprimers as sp
from chemdraw import duplex_rows, panel, workflow_from_protocol_graph, workflow_panel
from page import caveat, head, info
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page

OUT = HERE.parent / "emp-its.html"


def render():
    graph = M.protocol_graph()
    plan = graph.sequencing["library"]
    return assemble_page(graph, [
        head(M.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{M.TITLE}</h1>',
        '<p>Profile fungal communities by sequencing ITS1 amplicons from environmental DNA.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_content_table(plan.library, plan.primers, acquired_roles=plan.acquired_roles),
        panel(duplex_rows(plan.library), cls="long", caption=M.FINAL_CAPTION),
        '<p>Read 1 enters ITS1 from the ITS1f side. Read 2 enters from the ITS2 side. '
        'The separate custom index read reports the sample’s 12-base Golay barcode. '
        'Template read lengths remain unassigned for this preparation.</p>',
        caveat(M.CAVEAT),
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        '<p>The fusion primers add platform arms and the sample barcode as they amplify ITS1. '
        'Cleaned amplicons from different samples retain their distinct barcodes in the pool.</p>',
        workflow_panel(workflow_from_protocol_graph(graph, "library"), cls="long"),
        '<details><summary>Full amplification, pooling, cleanup and material outcomes</summary>',
        WorkflowSection("Complete molecular preparation"),
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '<details><summary>Custom primer contacts and Illumina platform guidance</summary>',
        info(M.SOURCE),
        sp.section(plan.library, plan.primers, intro=M.SEQUENCING_INTRO,
                   required_roles=plan.acquired_roles, show_read_content=False),
        f'<p>{plan.limitation}</p>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p></main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
