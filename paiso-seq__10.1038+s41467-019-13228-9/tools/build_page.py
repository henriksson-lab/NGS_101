#!/usr/bin/env python3
"""Build the 2019 bulk mouse-oocyte PAIso-seq readout and workflow."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "paiso-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    template = graph.materials["library"].chemical_state
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p><strong>Polymerase reads</strong> traverse the same SMRTbell insert '
        'repeatedly. The resulting <strong>circular consensus</strong> reports the '
        'cDNA isoform, the copied native RNA tail and the 16-base inline sample barcode.</p>',
        panel(M.smrtbell_rows(template), cls="long",
              caption="2019 bulk mouse-oocyte SMRTbell with the BC3 sample barcode. "
                      "The hairpin sequences, ligation geometry and sequencing primer site remain unassigned."),
        AnnotationSlot.INTRO,
        '<h2>How the native RNA tail enters the library</h2>',
        '<p>The DNA guide adds a barcode and an RT landing site beyond the original RNA tail. '
        'After USER cleavage, the extended RNA is recovered from the column and copied into cDNA. '
        'Two size-selected portions of the amplified cDNA are pooled before the hairpins close the library.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("digested", "rna"),
            ("amplified", "eluted_rna"),
            ("library", "selected"),
        )),
        AnnotationSlot.AFTER_WORKFLOW,
        '<details><summary>SMRTbell kit versions and sequencing limits</summary>',
        info(M.CAVEAT), info(graph.sequencing["loaded_smrtbell"].limitation), '</details>',
        '<details><summary>Deposited reads and consensus filtering</summary>',
        sp.read_spec_table(M.READ_SPECS),
        '<p>The two bulk deposits are described as CCS. Consensus generation admitted one pass. '
        'Downstream analysis generally required ten passes.</p>',
        '</details>',
        '<details><summary>2019 guide and primer orders</summary><seq>',
        *oligo_rows(M.oligos()), '</seq></details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
