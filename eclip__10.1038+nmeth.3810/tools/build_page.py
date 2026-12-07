#!/usr/bin/env python3
"""Build the eCLIP workflow and sequencing readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import eclip as M
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page, sequencing_limitation

OUT = HERE.parent / "eclip.html"


def render(protocol) -> str:
    graph = protocol.protocol_graph()
    plan, = graph.sequencing.values()
    unpaired = tuple(s.name + "'" for s in plan.library if s.is_role_token())
    return assemble_page(graph, (
        head(protocol.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{protocol.TITLE}</h1>', info(protocol.SOURCE), info(protocol.SUMMARY),
        f'<p class="research-notes"><a href="{protocol.NOTES}">Research notes</a></p>',
        f'<div class="caveat">{protocol.CAVEAT}</div>', AnnotationSlot.INTRO,
        '<h2>Sequencing readout</h2>', info(protocol.SEQUENCING_INTRO),
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              plan.read_uses, plan.acquired_roles,
                              unassigned_roles=plan.unassigned_roles),
        sequencing_limitation(plan),
        '<h2>Library preparation</h2>',
        protocol_graph_panels(graph, collapse_precursors=True),
        '<details><summary>Library and sequencing-primer diagrams</summary>',
        panel(duplex_rows(plan.library, label="library", unpaired=unpaired), cls="long", caption=protocol.FINAL_CAPTION),
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   show_read_content=False),
        '</details>',
        '<details><summary>Founding PCR extension views</summary>',
        *(f'<h3>{title}</h3>{markup}' for title, markup in protocol.TOPOLOGY_PANELS),
        '</details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(M), encoding="utf-8")
    print(f"wrote {OUT}")
