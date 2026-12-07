#!/usr/bin/env python3
"""Build the retained-poly(A) TruSeq workflow and conditional readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "truseq-stranded-mrna.html"


def render() -> str:
    graph = M.protocol_graph()
    terminal, = graph.sequencing
    compact = workflow_from_protocol_graph(graph, terminal, stop_steps={"recapture_polya"})
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        f'<div class="caveat">{M.CAVEAT}</div>',
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS, M.SEQUENCING_ENDING),
        info(M.SEQUENCING_UNAVAILABLE),
        '<h2>Library preparation</h2>',
        '<p>The workflow starts from bead-enriched RNA after the second poly(A) capture.</p>',
        workflow_panel(compact),
        '<details><summary>Full workflow, including both captures and analytical branches</summary>',
        protocol_graph_panels(graph, collapse_precursors=True),
        AnnotationSlot.AFTER_WORKFLOW, '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
