#!/usr/bin/env python3
"""Build a retained-strand scSPLAT workflow and reported acquisition."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "scsplat.html"


def render() -> str:
    graph = M.protocol_graph()
    terminal, = graph.sequencing
    plan = graph.sequencing[terminal]
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p><a href="#sequencing-readout">Sequencing readout</a> · '
        f'<a href="{M.NOTES}">Research notes</a></p>',
        AnnotationSlot.INTRO, f'<div class="caveat">{M.CAVEAT}</div>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS, M.SEQUENCING_ENDING), info(plan.limitation),
        '<h2>Library preparation</h2>',
        '<p>The first view opens with the released barcoded strand. Earlier per-well '
        'synthesis from the SSO_H random primer installed the six-base inline cell '
        'barcode before pooling. Splinted ligation adds the opposite adapter here.</p>',
        protocol_graph_panels(graph, first_view=((terminal, "single_strand"),)),
        '<details><summary>Full oligo orders</summary><seq>',
        *oligo_rows(M.oligos()), '</seq></details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
