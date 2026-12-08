#!/usr/bin/env python3
"""Build the native Slide-seqV2 readout and connected library workflow."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import slide_seqv2 as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "slide-seqv2.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    _, _, _, caption, intro = M.FINAL_LIBRARIES[0]
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              plan.read_uses, plan.acquired_roles),
        '<p>The Version of Record reports 44 Read 1 cycles. The earlier PMC author '
        'manuscript reports 42. The displayed run uses the Version of Record.</p>',
        panel(duplex_rows(plan.library, label="library"), cls="long", caption=caption),
        '<p>Optical puck decoding provides the coordinate lookup separately. The '
        'represented Chemgenes bead has 15 barcode bases, of which 14 are optically '
        'decoded. A separate custom bead order prints a shorter second barcode block.</p>',
        '<h2>From the Chemgenes bead to the mixed TruSeq–Nextera library</h2>',
        '<p>Bead-primed copying gives cDNA its spatial barcode and UMI. Template '
        'switching and second-strand synthesis precede preamplification. '
        'Tagmentation and P5/N7xx amplification select the barcode-bearing fragment.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("switched", "captured"),
                        ("duplex", "ss_beads"),
                        ("tagged", "clean_cdna"),
                        ("pcr_library", "tagged")),
        ),
        '<details><summary>Bead variants, oligo orders and sequencing-primer placement</summary>',
        info(M.CAVEAT), AnnotationSlot.INTRO, '<seq>', *oligo_rows(M.oligos()), '</seq>',
        sp.section(plan.library, plan.primers, intro=intro, required_roles=plan.required_roles,
                   show_read_content=False),
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
