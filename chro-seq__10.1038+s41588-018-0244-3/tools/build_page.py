#!/usr/bin/env python3
"""Build the Jurkat ChRO-seq readout and retained library route."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, assemble_page

OUT = HERE.parent / "chro-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2>From the recovered RNA 3′ end to a sequencing duplex</h2>',
        '<p>The recovered fragment carries biotin incorporated near the nascent RNA 3′ end. '
        'Streptavidin recovery keeps this labelled region in the selected material.</p>',
        f'<p>{M.CAVEAT}</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(("library", "first_rna"),)),
        SequencingReadout(
            "jurkat_submitted_library", caption="Inferred TruSeq duplex for the selected Jurkat ChRO-seq libraries",
            note="The inferred Read 1 contact ends at the VRA3 junction and reads toward VRA5. "
                 "The mapped read’s 5′ end represents the nascent RNA 3′ end "
                 "and locates the run-on signal on the genome.",
            reads=(SourceRead("Read 1", None, "Nascent RNA cDNA, starting at the original 3′ end", "include"),),
        ),
        '<details><summary>ChRO, leChRO and sample-specific molecule identifiers</summary>',
        AnnotationSlot.SEQUENCING, '</details>',
        '<details><summary>Predecessor oligo orders and primer contacts</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
