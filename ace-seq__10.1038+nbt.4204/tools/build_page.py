#!/usr/bin/env python3
"""Build the ACE-treated genomic DNA library view."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as S
from seqprimers import read_spec, read_spec_table
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info, table
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "ace-seq.html"


def render() -> str:
    graph = S.protocol_graph()
    plan = graph.sequencing["submitted_ace_library"]
    library = graph.materials["submitted_ace_library"].state
    unpaired = tuple(part.name + "'" for part in library if part.is_role_token())
    base_paths = [S.ace_path(base).states for base in ("C", "5mC", "5hmC")]
    return assemble_page(graph, (
        head(S.SPEC.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{S.SPEC.TITLE}</h1>', info(S.SPEC.SOURCE),
        f'<p><a href="{S.SPEC.NOTES}">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        read_spec_table(
            [read_spec("Read 1", plan.read_lengths.get("Read 1"),
                       "ACE-treated mammalian genomic insert", "include")],
            "Published single-end NextSeq 500 run. The 150-cycle kit identifies "
            "the reagent pack; the acquired Read 1 and index cycles remain open."),
        table(("Starting base", "After protection", "Before PCR", "Expected call"),
              base_paths),
        panel(duplex_rows(library, label="Set A reference", unpaired=unpaired),
              cls="long", caption=S.SPEC.FINAL_CAPTION),
        '<h2>From the protected base to a genomic sequencing read</h2>',
        '<p>Glucosylation protects the original 5hmC. The illustrated '
        'deamination turns C and 5mC into physical U, which is copied as T. '
        'The retained converted DNA enters the Swift library workflow.</p>',
        '<p>The study kit revision, actual adapter bodies and primer contacts, '
        'and sample-index choice remain open. The sources also report different '
        'conversion-control amounts.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("glucosylated_dna", "fragmented_dna"),
                        ("ace_treated_dna", "denatured_dna"),
                        ("extended_dna", "recovered_converted_dna"),
                        ("ligated_dna", "post_extension_eluate"),
                        ("amplified_library", "retained_indexing_precursor")),
        ),
        '<details><summary>Reference kit and conversion controls</summary>',
        AnnotationSlot.INTRO, AnnotationSlot.AFTER_WORKFLOW,
        '<p>These primers assay conversion controls and do not construct the library.</p>',
        '<seq>', *S.SPEC.oligos(), '</seq></details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
