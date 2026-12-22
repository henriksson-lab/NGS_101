#!/usr/bin/env python3
"""Build a molecular workflow and sequencing readout of the native HDST tissue library."""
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

OUT = HERE.parent / "hdst.html"


def render() -> str:
    graph = M.protocol_graph()
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p><a href="{M.NOTES}">Research notes</a></p>',
        '<p>The mouse olfactory-bulb preparation attaches a spatial address and UMI to '
        'transcript cDNA on optically decoded beads. '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From bead capture through T7 amplification and indexing</h2>',
        '<p>Permeabilization lets tissue RNA reach bead-linked poly(dT). SuperScript III extends '
        'that bead DNA, so the first cDNA carries the spatial tags. USER releases '
        'the extended strand. The paired T7 template makes antisense RNA, which '
        'acquires a 3′ DNA adapter. Copying that adapter primes the second cDNA, '
        'and indexing PCR gives the library its P5 and P7 ends. The later contacts '
        'are inferred from the library method the authors cite.</p>',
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
        SequencingReadout("library", caption=M.FINAL_CAPTION, reads=M.READ_SPECS,
                           after_html="<p>The independent breast-tumor run used 150 cycles on each read.</p>"),
        '<details><summary>Oligo orders, primer contacts and source limits</summary>',
        info(M.CAVEAT),
        f'<p>The mouse olfactory-bulb capture follows the '
        f'<a href="{M.CAPTURE_GUIDE}#page=19">Salmén tissue capture and first-strand procedure</a> '
        'with the tissue treatment and bead substrate specified by HDST.</p>',
        AnnotationSlot.AFTER_WORKFLOW,
        '<seq>', *oligo_rows(M.oligos()), '</seq>', '</details></div>',
    ), collapse_detail_views=False)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
