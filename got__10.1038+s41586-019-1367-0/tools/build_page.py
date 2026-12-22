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
from protocol_views import HandoffSection, SequencingReadout, assemble_page

OUT = HERE.parent / "got.html"


def render() -> str:
    graph = M.protocol_graph()
    genotype = SequencingReadout(
        "genotype_library",
        caption="INFERRED — indexed linear CALR library, zero-stagger example",
        after_html="<p>The genotype library was sequenced with expression on HiSeq 2500 "
                   "or separately on MiSeq. The source does not assign a particular instrument "
                   "run to the zero-stagger illustration.</p>",
    )
    expression = SequencingReadout(
        "expression_index_cleanup_retained",
        caption="INFERRED — Chromium 3′ v2 expression library, barcode-bearing class",
    )
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>',
        info('Defining source <a href="https://doi.org/10.1038/s41586-019-1367-0">'
             'Nam et al., <i>Nature</i> (2019)</a>.'),
        '<p>The native linear 3′ v2 route links a transcribed CALR variant to the cell '
        'barcode in a matched expression library. <a href="#sequencing-readout">'
        'Sequencing readout</a></p>',
        AnnotationSlot.INTRO,
        '<h2>How the transcript variant stays linked to its cell barcode</h2>',
        '<p>The two libraries share a cDNA preparation. Target PCR preserves the bead-derived '
        'identifiers while enriching the CALR transcript interval. The expression aliquot '
        'retains the barcode-bearing fragments through Chromium 3′ v2 library finishing.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("native_amplified", "first_cdna"),
            ("genotype_aliquot", "native_cleanup_retained"),
            ("reamplified", "genotype_aliquot"),
            ("target_pcr_product", "reamp_cleanup_retained"),
            ("index_pcr_product", "target_cleanup_retained"),
            ("expression_prepared_ends", "expression_remainder"),
            ("expression_ligated", "expression_prepared_ends"),
            ("expression_index_product", "expression_ligation_cleanup_retained"),
        )),
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        '<h3>Targeted genotype library</h3>',
        genotype.render_library(graph),
        '<h3>Matched expression library</h3>',
        expression.render_library(graph),
        '</section>',
        '<details><summary>Chromium input, ordered PCR primers and separate GoT variants</summary>',
        HandoffSection(),
        f'<div class="caveat">{M.CAVEAT}</div><seq>', *oligo_rows(M.oligos()), '</seq>',
        '</details>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '</div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
