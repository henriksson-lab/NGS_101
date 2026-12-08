#!/usr/bin/env python3
"""Build a sequencing-first view of the MATQ-seq library."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import matq_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "matq-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["library"]
    library = plan.library
    unpaired = tuple(s.name + "'" for s in library if s.is_role_token())
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS, "The defining Methods report a NextSeq 500 "
                           "2×75 kit. Supplementary Figure 21 reports 85 bases per mate. "
                           "The relationship between the runs remains open."),
        panel(duplex_rows(library, label="library", unpaired=unpaired), cls="long",
              caption=M.FINAL_CAPTION),
        '<p>The six-base UMI comes from the second-strand primer. Its position in '
        'the acquired reads after conversion and shearing remains unassigned.</p>',
        '<h2>From mixed priming to the sheared cDNA library</h2>',
        '<p>Repeated priming copies RNA into cDNA. A variable dC tail provides a '
        'site for the GGG tip of the UMI-bearing second-strand primer. GAT27 '
        'amplification precedes 3NGAT24 conversion. Sheared amplicons receive '
        'TruSeq-family library ends.</p>',
        '<p>The Methods and supplement give different GAT27 amplification programs. '
        'The retained path follows the supplement.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("first_strand", "rna"),
                        ("second_strand_product", "cleaned"),
                        ("converted", "conversion_input"),
                        ("fragments", "amplified"),
                        ("ligated", "size_selected"),
                        ("amplified_library", "library_pcr_input")),
        ),
        '<details><summary>Source differences, inferred primer contacts and oligo orders</summary>',
        info(M.CAVEAT), AnnotationSlot.INTRO, AnnotationSlot.AFTER_WORKFLOW,
        '<seq>', *oligo_rows(M.oligos()), '</seq>', '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
