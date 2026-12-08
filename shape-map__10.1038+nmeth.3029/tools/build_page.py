#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import shape_map as M
import seqprimers as sp
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "shape-map.html"


def render(protocol=M):
    graph = protocol.protocol_graph()
    return assemble_page(graph, (
        head(protocol.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{protocol.TITLE}</h1>',
        f'<p class="research-notes"><a href="{protocol.NOTES}">Research notes</a></p>',
        info(protocol.SOURCE),
        '<p>This branch follows the endogenous 16S rRNA of <i>E. coli</i> DH5α. '
        'Within the cDNA insert, substitutions and deletions record where reverse transcription '
        'read through a modified RNA base.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(protocol.READ_SPECS, protocol.READ_SPECS_NOTE),
        f'<p>{protocol.SEQUENCING_ENDING}</p>',
        panel(protocol.truseq_reference(joined=True).rows(), cls="long",
              caption="Inferred local cDNA–TruSeq reference contact before library PCR. "
              "The native 16S library’s final arms and sequencing entry sites remain open."),
        '<h2>How the RNA signal becomes sequence variation</h2>',
        '<p>Reverse transcription across modified RNA carries the signal into cDNA. '
        'Second-strand synthesis preserves it in duplex DNA. End preparation allows '
        'adapter attachment so that library PCR can copy the insert.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True, first_view=(
            ("fragment_out", "modification_cleanup_out"),
            ("reverse_transcribe_out", "fragment_desalt_out"),
            ("second_strand_out", "rt_desalt_out"),
            ("da_tail_out", "repair_cleanup_out"), ("adapted", "da_tail_out"), ("library", "adapted"),
        )),
        '<details><summary>16S reference scope and library preparation evidence</summary>',
        f'<p>{protocol.CAVEAT}</p>',
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW, AnnotationSlot.SEQUENCING,
        '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
