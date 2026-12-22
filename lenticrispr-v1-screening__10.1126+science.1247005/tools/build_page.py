#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import lenticrispr_v1 as P
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, assemble_page

OUT = HERE.parent / "lenticrispr-v1-screening.html"


def render() -> str:
    graph = P.protocol_graph()
    final = graph.materials["library"]
    plan = graph.sequencing[final.id]
    return assemble_page(graph, (
        head(P.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{P.TITLE}</h1>', info(P.SOURCE),
        f'<p class="research-notes"><a href="{P.NOTES}">Research notes</a></p>',
        '<h2>From harvested genomic DNA to the screen library</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, final.id, stop_steps={"extract"}), cls="long"),
        SequencingReadout(
            "library",
            caption="Screen library, P5 and P7 from the printed second-PCR primers",
            note="Read 1 enters the Read 1 arm and crosses the stagger, the 8 bp "
                 "barcode and the 24 nt hU6 site before it reaches the guide, so "
                 "one read carries both the sample identity and the guide "
                 "identity. The barcode is inline, not a separate index read.",
        ).render(graph),
        '<details><summary>Stagger members, barcode members and acquired cycles</summary>',
        AnnotationSlot.SEQUENCING, info(P.SEQUENCING_ENDING), info(plan.limitation),
        '</details>',
        '<details><summary>Historical preparation and separately scoped references</summary>',
        info(P.CAVEAT), AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW,
        protocol_graph_panels(graph, collapse_precursors=True), AnnotationSlot.AFTER_WORKFLOW,
        *(panel(duplex_rows(state, unpaired=tuple(part.name + "'" for part in state if part.is_role_token())),
                caption=caption) for _, state, caption in P.EXTRA_MOLECULAR_STATES),
        '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
