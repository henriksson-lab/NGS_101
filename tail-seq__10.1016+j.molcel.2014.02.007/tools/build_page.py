#!/usr/bin/env python3
"""Build a retained-terminal RNA view of TAIL-seq."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import tail_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import PrimerBindingSection, assemble_page

OUT = HERE.parent / "tail-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    terminal, = graph.sequencing
    plan = graph.sequencing[terminal]
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles, unassigned_roles=plan.unassigned_roles),
        panel(duplex_rows(plan.library, label="sample library duplex"), cls="long",
              caption=M.FINAL_CAPTION),
        '<p>HiSeq 2500 acquires 51 and 251 cycles. The 15 degenerate bases and '
        'the five-base delimiter leave up to 231 Read 2 cycles for the native RNA end. '
        'The authors accepted initial base-call estimates below 8 nt during processing. '
        'They estimated longer poly(A) tracts from normalized T fluorescence and excluded '
        'tails below 8 nt from the reported poly(A) analysis.</p>',
        '<p>The read positions are inferred from the printed adapters and RT primer. '
        'The widths of the variable regions are schematic.</p>',
        '<h2>From the native RNA end to an indexed duplex</h2>',
        '<p>The biotinylated adapter marks the native 3′ end before digestion. '
        'After capture and size selection, the RNA 5′ adapter supplies the other PCR contact. '
        'The 3′ adapter carries the RT primer site and the sequence used to locate the start of the RNA end in Read 2.</p>',
        protocol_graph_panels(graph, first_view=(
            ("captured", "rna"),
            ("primed_rna", "repaired"),
            ("indexed_duplex", "forward_copy"),
        )),
        AnnotationSlot.AFTER_WORKFLOW,
        '<details><summary>Derived sequencing-primer placements and index limits</summary>',
        PrimerBindingSection(terminal, "Read 1 and Read 2 contacts",
                             "Primer placement on the sample library", show_read_content=False),
        '</details>',
        '<details><summary>Adapter and primer orders</summary>',
        info(M.CAVEAT), '<seq>', *oligo_rows(M.oligos()), '</seq>',
        '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
