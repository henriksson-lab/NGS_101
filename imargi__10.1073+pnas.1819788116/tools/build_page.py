#!/usr/bin/env python3
"""Build the native iMARGI workflow and readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel
from page import head, info
from protocol_views import WorkflowSection, assemble_page, sequencing_limitation

OUT = HERE.parent / "imargi.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    library = plan.library
    unpaired = tuple(s.name + "'" for s in library if s.is_role_token())
    note, discrepancies = M.CAVEAT.split('Published citation discrepancy:', 1)
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        f'<div class="caveat">Published citation discrepancy:{discrepancies}</div>',
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS, M.SEQUENCING_ENDING),
        sequencing_limitation(plan),
        '<h2>Library preparation</h2>', WorkflowSection('iMARGI library preparation'),
        '<details><summary>Oligo orders and supporting library view</summary>',
        info(note), '<seq>', *oligo_rows(M.oligos()), '</seq>',
        panel(duplex_rows(library, label="library", unpaired=unpaired),
              cls="long", caption=M.FINAL_CAPTION),
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
