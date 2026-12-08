#!/usr/bin/env python3
"""Build the scGET-seq readout from modality-tagged fragments."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import scget_seq as P
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations

OUT = HERE.parent / "scget-seq.html"


def render() -> str:
    graph = P.protocol_graph()
    plan = graph.sequencing["library"]
    mates = tuple(primer for primer in plan.primers if primer.role in plan.acquired_roles)
    return "\n".join((
        head(P.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{P.TITLE}</h1>', info(P.SOURCE),
        '<p>The modality barcode in Read 1 identifies the tagging class. '
        'The genomic mates map the fragment to its chromatin region.</p>',
        '<section id="sequencing-readout"><h2>Sequencing readout</h2>',
        info(P.SEQUENCING_INTRO),
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              plan.read_uses, plan.acquired_roles,
                              unassigned_roles=plan.unassigned_roles,
                              read_length_basis=plan.read_length_basis),
        sp.diagram(plan.library, mates,
                   'Representative TnHME-A.4 library. The source custom Read 1 primer '
                   'starts at the inline modality barcode, then reads the mosaic end '
                   'and genomic DNA. Read 2 enters the genomic insert from the opposite end.'),
        info(P.SEQUENCING_LIMITATION),
        '<p>A later protocol lists a dedicated Index 2 primer. Its printed sequence '
        'has no exact landing on this representative 2022 duplex, so the original '
        'index acquisition and primer assignment remain open.</p>',
        '</section>', '<h2>Retained molecular route</h2>',
        '<p>Starting from modality-tagged fragments, Chromium linear amplification '
        'adds the same type of cell identifier to each class. The indexed P7 '
        'primer makes the opposing strand. PCR completes the library, preserving '
        'the internal modality barcode.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("library", "modality_tagged_fragments"),)),
        '<details><summary>Index-primer reference, PCR contacts and oligo orders</summary>',
        sp.diagram(plan.library, plan.primers,
                   'Compatible kit i7 primer reference and original biological mates. '
                   'The original i7 acquisition remains open.'),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        info(P.CAVEAT),
        '<h3>Oligo orders</h3><seq>', *oligo_rows(P.oligos()), '</seq>',
        '</details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
