#!/usr/bin/env python3
"""Build native scSPRITE library and sequencing views."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import scsprite as M
import seqprimers as sp
from chemdraw import duplex_rows, panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page, sequencing_limitation

OUT = HERE.parent / "scsprite.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    library = plan.library
    unpaired = tuple(s.name + "'" for s in library if s.is_role_token())
    note, support = M.CAVEAT.split("The original SPRITE", 1)
    support, geometry_note = support.split("The inherited SPRITE guide", 1)
    geometry_note, support_tail = geometry_note.split("The companion view", 1)
    support_tail, scope_note = support_tail.split("Source-scope discrepancy:", 1)
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<div class="caveat">',
        info('The inherited SPRITE guide' + geometry_note),
        info('Source-scope discrepancy:' + scope_note),
        '</div>',
        '<h2>Sequencing readout</h2>', info(note),
        sp.read_spec_table(M.READ_SPECS, M.SEQUENCING_INTRO),
        sequencing_limitation(plan),
        '<h2>Library preparation</h2>', WorkflowSection('scSPRITE library preparation'),
        '<details><summary>Identifier order and supporting molecular diagrams</summary>',
        info('The original SPRITE' + support + 'The companion view' + support_tail),
        panel(duplex_rows(library, label="library", unpaired=unpaired),
              cls="long", caption=M.FINAL_CAPTION),
        AnnotationSlot.AFTER_WORKFLOW, '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
