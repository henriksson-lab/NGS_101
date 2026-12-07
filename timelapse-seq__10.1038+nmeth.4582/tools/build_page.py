#!/usr/bin/env python3
"""Build a retained-RNA TimeLapse-seq workflow and its source-qualified readout."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_views import assemble_page

OUT = HERE.parent / "timelapse-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    terminal, = graph.sequencing
    compact = workflow_from_protocol_graph(graph, terminal, stop_steps={'extract_rna'})
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        f'<div class="caveat">{M.CAVEAT}</div>',
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS, M.SEQUENCING_ENDING),
        info(M.SEQUENCING_UNAVAILABLE),
        '<h2>Recoding and library preparation</h2>',
        '<p>The workflow starts with the retained total RNA eluted from K562 cells '
        'after the four-hour pulse.</p>', workflow_panel(compact),
        '<details><summary>Full workflow, including pulse, RNA recovery and analytical material</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
