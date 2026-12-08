#!/usr/bin/env python3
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
from protocol_views import HandoffSection, assemble_page

OUT = HERE.parent / "got.html"


def render() -> str:
    graph = M.protocol_graph()
    genotype = graph.materials["genotype_library"]
    expression = graph.materials["expression_index_cleanup_retained"]
    expression_reads = (
        sp.read_spec("Read 1", "unassigned", "Cell barcode and UMI in the v2 reference", "extract"),
        sp.read_spec("Index 1 (i7)", "unassigned", "Sample index in the v2 reference", "demultiplex"),
        sp.read_spec("Read 2", "unassigned", "Transcript sequence in the v2 reference", "include"),
    )
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>',
        info('Defining source: <a href="https://doi.org/10.1038/s41586-019-1367-0">'
             'Nam et al., <i>Nature</i> (2019)</a>.'),
        '<p>The native linear 3′ v2 route links a transcribed CALR variant to the cell '
        'barcode in a matched expression library.</p>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<h3>Targeted genotype library</h3>',
        sp.read_spec_table(M.READ_SPECS, "The author manuscript reports 26 cycles on Read 1, "
                           "98 or 130 on Read 2 and 8 on the sample index. The genotype "
                           "library could be sequenced with expression on HiSeq 2500 or separately on MiSeq."),
        panel(genotype.state.rows(),
              caption="Conditional indexed CALR product. The complete native primer-entry geometry remains open."),
        '<h3>Matched expression library</h3>',
        sp.read_spec_table(expression_reads, "CG00052 Rev D gives the independent Chromium 3′ v2 "
                           "expression read assignments. The study does not assign a separate executed "
                           "cycle mask to this branch."),
        panel(expression.state.rows(omit=("residual",)),
              caption="Regional v2 expression library. The barcode and UMI derive from the same upstream cDNA preparation."),
        '<h2>How the transcript variant stays linked to its cell barcode</h2>',
        '<p>The amplified Chromium cDNA is split into genotype and expression aliquots. '
        'The targeted PCR selects the CALR transcript interval while retaining the bead-derived '
        'identifiers. The second PCR adds the sample index. The separate expression aliquot '
        'continues through standard v2 library finishing.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("target_pcr_product", "reamp_cleanup_retained"),
            ("index_pcr_product", "target_cleanup_retained"),
            ("expression_ligated", "expression_fragment_selection_retained"),
            ("expression_index_product", "expression_ligation_cleanup_retained"),
        )),
        '<details><summary>Chromium input, supporting evidence and separate GoT variants</summary>',
        HandoffSection(), AnnotationSlot.INTRO,
        f'<div class="caveat">{M.CAVEAT}</div><seq>', *oligo_rows(M.oligos()), '</seq>',
        '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
