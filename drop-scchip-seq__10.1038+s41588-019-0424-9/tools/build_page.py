#!/usr/bin/env python3
"""Build Drop-scChIP-seq from selected promoter-bearing nucleosomes."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import HandoffSection, assemble_page

OUT = HERE.parent / "drop-scchip-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Read 1 covers genomic DNA in 50 cycles. Read 2 starts at the bead '
        'barcode in a 100-cycle recipe whose first four cycles are dark. '
        'Processing identifies the cell from three 20-base variable fields '
        'separated by fixed sequence.</p>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles, unassigned_roles=plan.unassigned_roles),
        panel(duplex_rows(plan.library, label="representative A01 indexed library"), cls="long",
              caption=M.FINAL_CAPTION),
        info(plan.limitation),
        '<h2>From a cell-barcoded nucleosome to the sequenced fragment</h2>',
        '<p>Three split-pool ligations build the bead barcode before it joins '
        'nucleosomal DNA with the SEQ1 promoter flank in a droplet. ChIP selects '
        'nucleosomes carrying the target histone mark. T7 transcription preserves '
        'their barcodes through linear amplification, reverse transcription and PCR.</p>',
        '<p>The article reverses the supplementary table references for the '
        'barcode plates and SEQ oligos. The diagram follows the original workbook.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("selected_templates", "chromatin"), ("ivt_rna", "recovered_ivt_template"),
            ("cdna", "recovered_ivt_rna"), ("pcr_library", "seq5_second_copy"),
            ("library", "pcr_library"),
        )),
        '<details><summary>Full oligo orders and supporting primer placement</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '<seq>', *oligo_rows(M.oligos()), '</seq>',
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   unassigned_roles=plan.unassigned_roles, show_read_content=False,
                   intro=M.FINAL_CAPTION),
        info(M.CAVEAT), HandoffSection(), '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
