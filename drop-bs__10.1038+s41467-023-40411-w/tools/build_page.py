#!/usr/bin/env python3
"""Build the Drop-BS workflow and sequencing readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import drop_bs as P
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page, sequencing_limitation

OUT = HERE.parent / "drop-bs.html"


def render() -> str:
    graph = P.protocol_graph()
    plan, = graph.sequencing.values()
    unpaired = tuple(s.name + "'" for s in plan.library if s.is_role_token())
    return assemble_page(graph, (
        head(P.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{P.TITLE}</h1>', info(P.SOURCE), info(P.SUMMARY),
        f'<p class="research-notes"><a href="{P.NOTES}">Research notes</a></p>',
        f'<div class="caveat">{P.CAVEAT}</div>', AnnotationSlot.INTRO,
        '<h2>Library preparation</h2>', WorkflowSection('Drop-BS library preparation'),
        '<h2>Sequencing readout</h2>', info(P.SEQUENCING_INTRO),
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              plan.read_uses, plan.acquired_roles,
                              unassigned_roles=plan.unassigned_roles),
        sequencing_limitation(plan),
        '<details><summary>Library and sequencing-primer diagrams</summary>',
        panel(duplex_rows(plan.library, label="library", unpaired=unpaired), cls="long", caption=P.FINAL_CAPTION),
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   show_read_content=False),
        '</details>',
        '<details><summary>Key oligo orders</summary><seq>',
        *oligo_rows(P.oligos()), '</seq></details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
