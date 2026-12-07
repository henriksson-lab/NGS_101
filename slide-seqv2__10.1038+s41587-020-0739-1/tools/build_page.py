#!/usr/bin/env python3
"""Build the native Slide-seqV2 readout and connected library workflow."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import slide_seqv2 as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page

OUT = HERE.parent / "slide-seqv2.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    _, _, _, caption, intro = M.FINAL_LIBRARIES[0]
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        AnnotationSlot.INTRO, f'<div class="caveat">{M.CAVEAT}</div>',
        '<h2>Sequencing readout</h2>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              plan.read_uses, plan.acquired_roles),
        '<p>The Version of Record reports 44 Read 1 cycles. The earlier PMC author '
        'manuscript reports 42. The displayed run uses the Version of Record.</p>',
        '<h2>Library preparation</h2>', WorkflowSection('Slide-seqV2 library preparation'),
        '<details><summary>Oligo orders, final library and sequencing-primer placement</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        panel(duplex_rows(plan.library, label="library"), cls="long", caption=caption),
        sp.section(plan.library, plan.primers, intro=intro, required_roles=plan.required_roles,
                   show_read_content=False),
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
