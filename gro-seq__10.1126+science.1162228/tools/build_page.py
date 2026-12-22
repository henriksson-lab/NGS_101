#!/usr/bin/env python3
"""Build original GRO-seq library chemistry and readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, assemble_page

OUT = HERE.parent / "gro-seq.html"


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    plan = graph.sequencing["library"]
    _, _, _, v1_library = M._copying_reference(M.V1_ADAPTER_3, "inverted dT")
    _, _, _, v15_library = M._copying_reference(M.V15_ADAPTER_3, "ddC")
    readout = SequencingReadout(
        "library", caption=M.FINAL_CAPTION,
        note="The 33-base Read 1 identifies the 5′ end of a fragment from BrU-labelled "
             "nascent RNA. Its mapped 5′ coordinate estimates where the run-on polymerase was engaged.",
        reads=(SourceRead("Read 1", plan.read_lengths["Read 1"],
                          "5′ end of the nascent-RNA-derived insert", "include"),),
    ).render(graph)
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From enriched RNA fragments to the size-selected library</h2>',
        '<p>The run-on labels nascent RNA with BrU. Fragmentation and the first affinity '
        'capture supply the RNA drawn here. Two later captures retain labelled RNA after '
        'the respective adapter ligations.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "recovered_library", stop_steps=frozenset({"first_extract"}),
            omit_unchanged=frozenset({"repair_extract", "second_release", "second_extract",
                                      "third_release", "third_extract", "allocate_rt"})),
            caption="From first-capture RNA to the recovered sequencing library"),
        readout,
        '<details><summary>Full run-on, BrU recovery and library preparation</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Compatible Small RNA v1 and v1.5 products</summary>',
        info(M.CAVEAT), AnnotationSlot.AFTER_WORKFLOW,
        sp.diagram(v1_library, M.SEQ_PRIMERS, caption="Small RNA v1 model (drawn in the workflow)",
                   short_labels=True),
        sp.diagram(v15_library, M.SEQ_PRIMERS, caption="Small RNA v1.5 compatibility model with ATC at the 3′ insert junction",
                   short_labels=True),
        '</details>',
        '<details><summary>Alignment trimming and rRNA filtering</summary>',
        AnnotationSlot.SEQUENCING, '</details>',
        '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
