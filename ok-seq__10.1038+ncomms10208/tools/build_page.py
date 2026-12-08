#!/usr/bin/env python3
"""Build OK-seq from captured-mark precursor and show the reported run."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import HandoffSection, assemble_page

OUT = HERE.parent / "ok-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The custom A1 primer reads the recovered Okazaki-fragment strand '
        'in a 51-base single-end run. Crick-mapped reads report rightward '
        'forks and Watson-mapped reads report leftward forks.</p>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles, unassigned_roles=plan.unassigned_roles),
        panel(duplex_rows(plan.library, label="representative directional library"),
              cls="long", caption=M.FINAL_CAPTION),
        '<p>The physical index is six bases long and its acquisition '
        'remains unassigned. The Methods describe a five-base truncation. '
        'The printed forward primer also lacks the usual first P5 base, '
        'and the diagram follows that printed sequence.</p>',
        '<h2>From the short nascent strand to the directional library</h2>',
        '<p>EdU and click labeling mark the selected short single strands. '
        'Directional A1/A2 ligation preserves the strand’s identity. '
        'Streptavidin captures the labeled fragments, and PCR and size '
        'selection produce the sequencing library.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("labelled_cells", "cells"), ("size_select_kept", "single_strands"),
            ("rna_hydrolysed", "size_select_kept"),
            ("ligated_fragments", "p30_cleanup_kept"), ("capture_kept", "ligated_fragments"),
            ("amplified", "pcr_aliquot"), ("size_selected_library", "minelute_kept"),
        )),
        '<details><summary>Full oligo orders and supporting primer placement</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '<seq>', *oligo_rows(M.oligos()), '</seq>',
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   unassigned_roles=plan.unassigned_roles, show_read_content=False,
                   intro=M.FINAL_CAPTION),
        info(M.CAVEAT), info(M.SEQUENCING_INTRO), info(plan.limitation), HandoffSection(),
        '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
