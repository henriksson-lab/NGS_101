#!/usr/bin/env python3
"""Build a retained-terminal RNA view of TAIL-seq."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import tail_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "tail-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    terminal, = graph.sequencing
    plan = graph.sequencing[terminal]
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p><a href="#sequencing-readout">Sequencing readout</a> · '
        f'<a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles, unassigned_roles=plan.unassigned_roles),
        info(M.SEQUENCING_INTRO), info(plan.limitation),
        '<p>The displayed sequencing-primer sites are derived from the printed '
        '5′-adapter and RT-primer sequences.</p>',
        '<h2>Library preparation</h2>',
        '<p>The first view opens with bead-captured native RNA termini. The 3′ adapter '
        'was ligated before partial RNase T1 digestion. Its biotin enables capture '
        'and its degenerate tract and delimiter enter Read 2.</p>',
        protocol_graph_panels(graph, first_view=((terminal, "captured"),)),
        '<details><summary>Full oligo orders and supporting primer placement</summary>',
        info(M.CAVEAT), AnnotationSlot.AFTER_WORKFLOW,
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   unassigned_roles=plan.unassigned_roles, show_read_content=False,
                   intro=M.FINAL_CAPTION),
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
