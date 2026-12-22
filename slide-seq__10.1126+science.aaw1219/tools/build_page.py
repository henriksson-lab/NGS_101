#!/usr/bin/env python3
"""Build original Slide-seq readout and Sequence2 library workflow."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, assemble_page

OUT = HERE.parent / "slide-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2>From the Sequence2 bead to the indexed cDNA library</h2>',
        '<p>The bead oligo supplies the spatial barcode and UMI. Reverse '
        'transcription and template switching precede bead-bound cDNA amplification. '
        'The printed TSO and SMART primer disagree at the inferred distal site. '
        'Tagmentation and index PCR then retain fragments that carry the bead end.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("rt_switch_out", "decode_strip_out"),
                        ("preamp", "recover_beads_out"),
                        ("tagment_out", "tag_aliquot"),
                        ("library", "native_handoff_out")),
        ),
        SequencingReadout(
            "loaded_lane_pool",
            caption="Inferred Sequence2 library with the published TruSeq5 and compatible N700 ends",
            note="Read 1 starts at the bead barcode. Read 2 reaches the transcript from the "
                 "tagmented end. The optical record maps bead codes to coordinates. It reports "
                 "14 bases, while the two Sequence2 barcode blocks total 15 bases.",
        ).render(graph),
        '<details><summary>Sequence1 comparison, decoding discrepancies and oligo orders</summary>',
        info(M.CAVEAT), AnnotationSlot.INTRO, AnnotationSlot.AFTER_WORKFLOW,
        '<seq>', *oligo_rows(M.oligos()), '</seq>', '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
