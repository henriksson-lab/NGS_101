#!/usr/bin/env python3
"""Build native GRID-seq library workflow and single-read interpretation."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import grid_seq as M
import seqprimers as sp
from chemdraw import duplex_rows, panel
from page import head, info
from protocol_views import WorkflowSection, assemble_page, sequencing_limitation

OUT = HERE.parent / "grid-seq.html"


def render(protocol=M) -> str:
    graph = protocol.protocol_graph()
    plan, = graph.sequencing.values()
    return assemble_page(graph, (
        head(protocol.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{protocol.TITLE}</h1>', info(protocol.SOURCE), info(protocol.SUMMARY),
        f'<p class="research-notes"><a href="{protocol.NOTES}">Research notes</a></p>',
        f'<div class="caveat">{protocol.CAVEAT}</div>',
        '<h2>Sequencing readout</h2>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              plan.read_uses, plan.acquired_roles,
                              unassigned_roles=plan.unassigned_roles),
        sequencing_limitation(plan),
        '<h2>Library preparation</h2>', WorkflowSection('GRID-seq library preparation'),
        '<details><summary>Conditional endpoint and sequencing-primer placement</summary>',
        panel(duplex_rows(plan.library, label="library"), cls="long", caption=protocol.FINAL_CAPTION),
        sp.section(plan.library, plan.primers, intro=protocol.SEQUENCING_INTRO,
                   required_roles=plan.required_roles, show_read_content=False),
        info(protocol.SEQUENCING_UNAVAILABLE), '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
