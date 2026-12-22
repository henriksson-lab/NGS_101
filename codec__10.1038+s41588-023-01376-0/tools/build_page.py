#!/usr/bin/env python3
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

OUT = HERE.parent / "codec.html"


def render():
    graph = M.protocol_graph()
    plan = graph.sequencing["loaded_library"]
    readout = SequencingReadout(
        "loaded_library",
        caption="CODEC linked-duplex library with outward Read 1 and Read 2 contacts",
        note="The adapter quartet ending in -1 illustrates both arms and primer contacts. "
             "Supplementary Table 1 does not say which Table 5 quartet the SPM library used; "
             "INFERRED — the central bridge is computed from bridge7 and a copy of bridge5.",
        reads=(
            SourceRead("Read 1", plan.read_lengths["Read 1"],
                       "UMI5, inline SID5, adapter T, then the original bottom-strand region.",
                       "extract_then_include"),
            SourceRead("Read 2", plan.read_lengths["Read 2"],
                       "UMI7, inline SID7, adapter T, then the original top-strand region.",
                       "extract_then_include"),
        ),
        after_html=(f'<p>{M.SEQUENCING_ENDING} The illustrated quartet has 3-base UMIs '
                    'and 18-base inline sample indexes.</p>'),
    )
    return assemble_page(graph, (
        head(M.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{M.TITLE}</h1>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        info(M.SOURCE),
        '<p>CODEC links copies of both original strands so one read pair can report '
        'both sides of a genomic duplex.</p>',
        '<h2>How both original strands enter one cluster</h2>',
        '<p>The starting duplex carries two 3′ dA ends from commercial end preparation. '
        'The adapter quadruplex attaches its two arms to opposite genomic ends. '
        'Strand displacement links the two original complements in one molecule '
        'before library PCR.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("adapted", "repaired"),
            ("linked", "adapted"),
            ("amplified", "linked_clean"),
        )),
        readout,
        '<details><summary>Adapter oligo orders and preparation variants</summary>',
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW, AnnotationSlot.AFTER_WORKFLOW,
        f'<p>{M.CAVEAT}</p><seq>',
        *oligo_rows(M.oligos()),
        '</seq>',
        '</details></div>',
    ), collapse_detail_views=True)


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
