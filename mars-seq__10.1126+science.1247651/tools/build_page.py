#!/usr/bin/env python3
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import mars_graph as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "mars-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["retained_library"]
    library = plan.library
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<p>The original 2014 mouse single-cell protocol pairs an RNA tag with the '
        'cell-well barcode and UMI added at first-strand synthesis.</p>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        AnnotationSlot.INTRO,
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS, M.READ_LIMIT),
        panel(duplex_rows(library, label="library", unpaired=unpaired),
              caption="INFERRED — native PCR daughter. The Read 1 side follows RT2 read from the reversed Table S7 string."),
        f'<div class="caveat">{M.CAVEAT}</div>',
        AnnotationSlot.SEQUENCING,
        '<h2>How the transcript tag acquires its identifiers</h2>',
        '<p>RT1 writes the well barcode and UMI into first-strand cDNA. Second-strand '
        'synthesis completes a T7 promoter for linear amplification. An adapter adds the '
        'inline pool barcode to fragmented antisense RNA. RT2 and PCR then make the '
        'paired-end DNA library.</p>',
        AnnotationSlot.BEFORE_WORKFLOW,
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("reverse_transcription_out", "mrna"),
            ("second_strand_out", "first_cleanup_out"),
            ("ivt_out", "ds_cleanup_out"),
            ("ligate_pool_adapter_out", "fragment_cleanup_out"),
            ("second_reverse_transcription_out", "ligate_pool_adapter_out"),
            ("library", "rt2_cleanup_out"),
        )),
        AnnotationSlot.AFTER_WORKFLOW,
        '<details><summary>Full oligo orders and conditional primer placement</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        sp.section(library, plan.primers, required_roles=plan.acquired_roles,
                   show_read_content=False, unassigned_roles=plan.unassigned_roles),
        '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
