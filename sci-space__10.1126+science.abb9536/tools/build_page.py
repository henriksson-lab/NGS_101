#!/usr/bin/env python3
"""Build a retained-nuclei view of sci-Space and its reported cycle mask."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_views import assemble_page

OUT = HERE.parent / "sci-space.html"


def render() -> str:
    graph = M.protocol_graph()
    terminal, = graph.sequencing
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        f'<div class="caveat">{M.CAVEAT}</div>',
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS, M.SEQUENCING_ENDING),
        '<h2>Library preparation</h2>',
        '<p>The first view starts after the indexed RT-primer annealing step. '
        'The retained preparation contains cellular RNA and the separate DNA hashes.</p>',
        protocol_graph_panels(graph, first_view=((terminal, "rt_anneal_out"),)),
        '<details><summary>Full oligo orders</summary><seq>',
        *oligo_rows(M.oligos()), '</seq></details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
