#!/usr/bin/env python3
"""Build original GRO-seq library chemistry and readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from chemdraw import (duplex_rows, panel, protocol_graph_panels,
                      workflow_from_protocol_graph, workflow_panel)
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "gro-seq.html"


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    plan = graph.sequencing["library"]
    library = plan.library
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p><strong>Read 1</strong> maps the 5′ end of a fragment from BrU-labelled nascent '
        'RNA. The mapped 5′ coordinate measures polymerase position. The historical '
        'sequencing-primer site remains unassigned.</p>',
        panel(duplex_rows(library, label="library", unpaired=unpaired), caption=M.FINAL_CAPTION),
        '<h2>From enriched RNA fragments to the size-selected library</h2>',
        '<p>The run-on labels nascent RNA with BrU. Fragmentation and the first affinity '
        'capture supply the RNA drawn here. Two later captures retain labelled RNA after '
        'the respective adapter ligations.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "gel_band", stop_steps=frozenset({"first_extract"}),
            omit_unchanged=frozenset({"repair_extract", "second_release", "second_extract",
                                      "third_release", "third_extract", "allocate_rt"})),
            caption="From first-capture RNA to the selected cDNA band"),
        '<details><summary>Full run-on, BrU recovery and library preparation</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Historical adapter ends and candidate GX2 contact</summary>',
        info(M.CAVEAT), AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '<details><summary>Read settings, alignment trimming and rRNA filtering</summary>',
        sp.read_spec_table(M.READ_SPECS),
        info(M.SEQUENCING_ENDING), AnnotationSlot.SEQUENCING, '</details>',
        '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
