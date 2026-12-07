#!/usr/bin/env python3
"""Build original CELLO-seq library workflow and nanopore readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from page import head, info
from protocol_views import WorkflowSection, assemble_page

OUT = HERE.parent / "cello-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    strand, = plan.acquired_roles
    readout = sp.read_spec_table((
        sp.ReadContent(strand, "variable",
                       "Inline cell barcode and patterned 22-base UMI with transcript-derived cDNA",
                       sp.READ_USES[plan.read_uses[strand]]),
    ), plan.limitation)
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        f'<div class="caveat">{M.CAVEAT}</div>',
        '<h2>Sequencing readout</h2>', readout, info(M.SEQUENCING_ENDING),
        '<h2>Library preparation</h2>', WorkflowSection('CELLO-seq library preparation'),
        '<details><summary>Full oligo orders</summary><seq>',
        *oligo_rows(M.oligos()), '</seq></details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
