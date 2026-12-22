#!/usr/bin/env python3
"""Build the diagram-centric Seq-Well chemistry page."""
from __future__ import annotations
import sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE)); sys.path.insert(0,str(HERE.parents[1]/"lib"))
import seq_well as S
from chemdraw import Segment,oligo,protocol_graph_panels
from page import head,info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, render_annotations
OUT=HERE.parent/"seq-well.html"


def sg(name,top,tag=None,**kw): return Segment(name=name,top=top,tag=tag,**kw)


def oligos() -> tuple[str, str]:
    rows=[oligo("Barcoded bead oligo",S.bead_primer(),five="5'-Bead-Linker-"),
          oligo("Template-switching oligo",S.tso(),three="-3' (terminal rGrGrG)"),
          oligo("SMART PCR primer",[sg("SMART handle",S.SMART_PCR,"tso")]),
          oligo("P5-SMART selective PCR primer",S.p5_hybrid(),three="-3' (two terminal phosphorothioates)"),
          oligo("Custom Read 1 primer",[sg("spacer + handle + AC",S.CUSTOM_R1,"r1")])]
    note=info('Source difference &mdash; P5-SMART modifications: Supplementary Table 1 prints the primer ending <code>&hellip;CAGAGT*A*C</code>, with phosphorothioate bonds before the last two bases. The Protocol Exchange protocol (doi:10.1038/protex.2017.006a) gives the same bases. Its protocols.io import (Version 1, reagent list) prints no <code>*</code>, and the Exchange&rsquo;s own export prints the end as <code>&hellip;CAGAGT**A**C</code> in a reagent list that shows raw formatting marks throughout. The page follows Supplementary Table 1. The Exchange copies are taken to have lost the marks in formatting, which is not confirmed.')
    return "<seq>\n"+"\n".join(rows)+"\n</seq>\n", note


def construction(graph)->str:
    return ('<h2>From bead capture to a barcode-bearing sequencing library</h2>\n'
            + info('Poly(A) RNA hybridizes to the bead, and reverse transcription copies it '
                   'behind a cell barcode and UMI. The template switch adds the SMART handle. '
                   'After amplification and tagmentation, selective PCR retains fragments '
                   'carrying the bead-derived end and finishes them with P5 and P7.')
            + protocol_graph_panels(graph, collapse_precursors=True, first_view=(
                ('captured_rna', 'well_lysate'),
                ('template_switched', 'recovered_beads'),
                ('amplified_cdna', 'smart_second_product'),
                ('selected_tagmented', 'tagmentation_aliquot'),
                ('library_spri_kept', 'neutralized_tagmented'),
                ('denatured_library_strand', 'retained_library'),
                ('nextseq_library', 'nextseq_loading_stock'),
            ))
            + render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True))


def render() -> str:
    graph = S.protocol_graph().require_publishable()
    orders, discrepancy = oligos()
    readout = SequencingReadout(
        "nextseq_library",
        caption="Bead-derived barcode and UMI at the custom Read 1 end of the library",
        note="The custom Read 1 primer reads the 12-base cell barcode and 8-base UMI in the "
             "illustrated bead design. Read 2 reads transcript cDNA from the opposite end. "
             "The i7 read identifies the sample when multiplexing. Read 1 length can vary with the bead lot.",
        after_html="<p>The duplex view maps primer contacts. The NextSeq loading stock carries the "
                   "denatured library strands, with the custom Read 1 primer supplied separately.</p>",
    )
    return "\n".join([
        head("Seq-Well library chemistry"),
        '<div class="wrap" data-protocol-complete="true">',
        '<h1>Seq-Well &mdash; barcoded-bead RNA capture in sealed microwells</h1>',
        info('Defining source: <a href="https://doi.org/10.1038/nmeth.4179">'
             'Gierahn et al., <i>Nature Methods</i> (2017)</a>. The inferred panels show one '
             'productive template switch and how the SMART primers copy its bead-bound product. '
             'The exact untemplated C count and efficiency remain open.'),
        '<p class="research-notes"><a href="01_seq-well.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        construction(graph),
        readout.render(graph),
        info('Supplementary Table 1 places two terminal phosphorothioate bonds in P5-SMART. '
             'The detailed protocol exports differ in their formatting. The model follows '
             'Supplementary Table 1.'),
        '<details><summary>P5-SMART modification provenance</summary>',
        discrepancy, '</details>',
        '<details><summary>Bead, switch and library oligo orders</summary>',
        orders, '</details>', '</div>',
    ])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__=="__main__": main()
