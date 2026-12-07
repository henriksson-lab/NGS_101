#!/usr/bin/env python3
"""Build the retained linker-bearing human NET-seq workflow and readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import human_net_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "human-net-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    terminal, = graph.sequencing
    plan = graph.sequencing[terminal]
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        f'<div class="caveat">{M.CAVEAT}</div>',
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS,
                           "Selected NextSeq 500 single-read 75-cycle run. The same Methods "
                           "also describe a HiSeq 2000 single-read 50-cycle run."),
        '<p>After removing the N6 barcode, the first aligned base reports the nascent RNA 3′ end.</p>',
        '<h2>Library preparation</h2>',
        '<p>The opening material is the size-selected RNA joined to the preadenylated N6 linker. '
        'The earlier 3′ ligation installs the N6 molecular barcode at the nascent RNA end.</p>',
        protocol_graph_panels(graph, first_view=((terminal, "selected_rna"),)),
        '<details><summary>Full oligo orders and custom primer placement</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   show_read_content=False, intro=M.SEQUENCING_INTRO),
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
