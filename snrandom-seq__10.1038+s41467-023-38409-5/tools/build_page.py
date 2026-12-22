#!/usr/bin/env python3
"""Build a view of the snRandom-seq production route and readout."""
from html import escape
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import snrandom_seq as M
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, assemble_page

OUT = HERE.parent / "snrandom-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["sequencing_stock"]
    readout = SequencingReadout(
        "sequencing_stock",
        caption="INFERRED — retained cDNA between standard full-length single-index adapter ends",
        note=f"The mouse-liver run {M.GSA_RUN} used paired-end NovaSeq 6000 S4 sequencing "
             "with a reported setting of 150 bases per mate.",
        reads=(
            SourceRead("Read 1", plan.read_lengths["Read 1"],
                       "30-base cell barcode and 8-base UMI used for identifier extraction.", "extract"),
            SourceRead("Read 2", plan.read_lengths["Read 2"],
                       "Transcript-derived sequence used for gene counting.", "include"),
        ),
        after_html=(
            '<p>The product carries three 10-base barcode blocks separated by TGGT and GAGA, '
            'followed by the 8-base UMI. The published analysis trims primer and dA-tail-derived bases. '
            'The archive metadata leave trimming before deposition unassigned. '
            f'<a href="{escape(M.GSA_LIBRARY_METADATA, quote=True)}">GSA {M.GSA_EXPERIMENT} '
            f'and {M.GSA_RUN} metadata</a></p>'
            f'<p>The project lists <code>{M.GSA_RUN}_f1.fq.gz</code> and '
            f'<code>{M.GSA_RUN}_r2.fq.gz</code> for the mouse-liver run. '
            'Stored mate lengths and index acquisition remain open. '
            f'<a href="{escape(M.GSA_PROJECT, quote=True)}">GSA project file listing</a></p>'
        ),
    )
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p><a href="{M.NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From nuclear RNA to the droplet-barcoded library</h2>',
        '<p>RNA is copied inside the nucleus after genomic DNA blocking. '
        'TdT adds a variable dA tail to the cDNA. In droplets, the released barcode primer binds the dA tail. Extension from '
        'the barcoded bead primer adds the three barcode blocks and UMI. '
        'The amplified cDNA receives ND607 library ends.</p>',
        '<p>The mouse-liver submission describes fragmented DNA at kit entry. Its '
        'fragmentation step and cut coordinates remain unassigned. The diagram shows '
        'the common ND607 library preparation from a representative retained cDNA molecule.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("sequencing_stock", "nucleus"),),
        ),
        readout.render(graph),
        '<details><summary>Adapter options, PCR copy views and oligo orders</summary>',
        info(M.CAVEAT),
        '<p>The recovered ND607 v23.1 manual independently documents full-length adapters '
        'and the shorter N321/N322 option with indexed PCR primers. Its end-preparation schedule '
        'differs from the one reported for the mouse-liver sample. '
        f'<a href="{M.ND607_V231_ARCHIVE}">Archived ND607 v23.1, §§06-2 and 08-1–3</a></p>',
        '<p>The drawn adapter ends follow the Vazyme N801/N802 and N805–N808 single-index guides, '
        'which print the same outer ends and sequencing-primer arms; the index field is shown with '
        'eight bases as in N805–N808. The ND607 manual also lists other adapter '
        'families, and the study does not name its stock, so the ends are inferred. '
        '<a href="https://www.lifesct.com/download/Manuals/N801-802-VAHTS-DNA-Adapter-Set.pdf">N801/N802 guide</a> · '
        '<a href="https://www.cellagentech.com/content/product_files/Vazyme/N805_N806_N807_N808_VAHTS_DNA_Adapters_Set3-Set6.pdf">N805–N808 guide</a></p>',
        M.sp.diagram(M.single_index_reference(plan.library),
                     M.SINGLE_INDEX_CONTACTS, caption="INFERRED — Index 1 contact on the standard single-index adapter"),
        AnnotationSlot.AFTER_WORKFLOW,
        '<seq>', *oligo_rows(M.oligos()), '</seq>', '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
