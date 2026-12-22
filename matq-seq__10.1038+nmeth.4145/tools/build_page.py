#!/usr/bin/env python3
"""Build the MATQ-seq reaction workflow and sequencing readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import matq_seq as M
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, assemble_page

OUT = HERE.parent / "matq-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<p><a href="#sequencing-readout">Sequencing readout</a></p>',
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
                        ("amplified_library", "library_pcr_input"),
                        ("sequencing_pool", "library")),
        ),
        '<details><summary>Source differences, inferred primer contacts and oligo orders</summary>',
        info(M.CAVEAT), AnnotationSlot.INTRO, AnnotationSlot.AFTER_WORKFLOW,
        f'<p><a href="{M.TRUSEQ_GUIDE_URL}">Illumina TruSeq adapter orders</a></p>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>', '</details>',
        SequencingReadout(
            "sequencing_pool",
            caption="Inferred MATQ fragment with the fixed ends shared by TruSeq LT and HT",
            note="The defining Methods report a NextSeq 500 2×75 kit. Supplementary Figure 21 "
                 "reports 85 bases per mate. The relationship between the runs remains open.",
            reads=(SourceRead("Read 1", 75, "MATQ cDNA from one fragment end", "include"),
                   SourceRead("Read 2", 75, "Opposite cDNA fragment end", "include")),
        ),
        '</div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
