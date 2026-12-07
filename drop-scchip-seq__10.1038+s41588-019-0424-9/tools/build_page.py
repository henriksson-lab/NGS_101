#!/usr/bin/env python3
"""Build Drop-scChIP-seq from selected promoter-bearing nucleosomes."""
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

OUT = HERE.parent / "drop-scchip-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    terminal, = graph.sequencing
    plan = graph.sequencing[terminal]
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p><a href="#sequencing-readout">Sequencing readout</a> · '
        f'<a href="{M.NOTES}">Research notes</a></p>',
        f'<div class="caveat">{M.CAVEAT}</div>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles, unassigned_roles=plan.unassigned_roles),
        info(plan.limitation),
        '<h2>Library preparation</h2>',
        '<p>The first view starts with immunoprecipitated nucleosomes. Three earlier '
        'split-pool ligations assembled the bead barcode. In droplets, that barcode '
        'and the SEQ1 promoter flank joined the nucleosomal DNA before ChIP. The '
        'retained DNA then provides the template for linear RNA amplification.</p>',
        protocol_graph_panels(graph, first_view=((terminal, "selected_templates"),)),
        '<details><summary>Full oligo orders and supporting primer placement</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '<seq>', *oligo_rows(M.oligos()), '</seq>',
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   unassigned_roles=plan.unassigned_roles, show_read_content=False,
                   intro=M.FINAL_CAPTION),
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
