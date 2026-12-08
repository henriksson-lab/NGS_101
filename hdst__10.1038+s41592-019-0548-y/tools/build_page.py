#!/usr/bin/env python3
"""Build a sequencing-first view of the native HDST tissue library."""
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

OUT = HERE.parent / "hdst.html"


def render() -> str:
    graph = M.protocol_graph()
    final = graph.materials["library"].state
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p><a href="{M.NOTES}">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS, "The retained route represents the mouse "
                           "olfactory bulb sample. The breast tumor cohort used a different run."),
        panel(final.rows(), cls="long",
              caption="Synthesis-based library view: 15/14/15 barcode bases, five UMI bases and unresolved outer ends"),
        '<p>Optical decoding links bead identities to array coordinates. The published '
        'computational Read 1 mask instead extracts barcode blocks of 15/15/16 bases '
        'and a six-base UMI. The synthesis and read-processing statements remain distinct.</p>',
        '<h2>From bead capture through T7 amplification and indexing</h2>',
        '<p>Bead-primed copying gives the cDNA its spatial tags. USER releases '
        'the extended strand. Second-strand synthesis makes an IVT template, '
        'and the resulting RNA receives a 3′ adapter before second RT. '
        'The delegated InPE1.0 primer matches the copied capture handle in the '
        'indexing PCR.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("rt_out", "decode_out"),
                        ("released", "digest_tissue_out"),
                        ("second_strand_out", "transferred_cdna"),
                        ("ivt_out", "repair_cleanup_out"),
                        ("rna_ligate_out", "ivt_cleanup_out"),
                        ("second_rt_copy_out", "rna_ligation_cleanup_out"),
                        ("pcr_preparation", "retained_second_cdna")),
        ),
        '<details><summary>Barcode source differences, inherited adapter comparison and oligo orders</summary>',
        info(M.CAVEAT), AnnotationSlot.AFTER_WORKFLOW,
        '<seq>', *oligo_rows(M.oligos()), '</seq>', '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
