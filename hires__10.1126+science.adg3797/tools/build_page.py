#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import HandoffSection, assemble_page

OUT = HERE.parent / "hires.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>One NovaSeq PE150 library contains both contact DNA and '
        'transcript-derived DNA. DNA pairs map to both sides of a contact. '
        'For RNA pairs, the GAT5-RT motif near the start of Read 2 identifies '
        'the class, the UMI supports deduplication, and Read 1 supplies '
        'the transcript alignment.</p>',
        sp.read_spec_table(M.READ_SPECS),
        panel(graph.materials["indexed"].state.rows(), cls="long",
              caption="Regional products from one indexed well. Contact DNA and "
                      "transcript-derived DNA are independent molecules in the same library."),
        info(plan.limitation),
        '<p>Native TruePrep ends, exact well indexes and sequencing-primer sites '
        'remain unassigned. The RNA-P7 interval is inferred from the printed '
        'RNA-P7 and GAT5-RT oligos.</p>',
        '<h2>From one nucleus to the two read classes</h2>',
        '<p>Reverse transcription adds the GAT5-RT region before DNA proximity '
        'ligation. Both molecule classes proceed through the same sorted well '
        'and tagmentation. RNA-P7 enriches the transcript-derived molecules '
        'before well-specific indexing and pooling.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("copied", "nuclei"), ("joined", "copied"), ("sorted", "joined"),
            ("amplified", "lysed"), ("tagged", "tagment_input"),
            ("enriched", "extended"), ("indexed", "prepared_indexing_mix"),
            ("joint_library", "pooled"),
        )),
        '<details><summary>Oligo orders, inferred transcript interval and source scope</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        AnnotationSlot.SEQUENCING, info(M.CAVEAT), HandoffSection(),
        '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
