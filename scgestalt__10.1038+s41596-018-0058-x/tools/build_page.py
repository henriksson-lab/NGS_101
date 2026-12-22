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
from protocol_views import SequencingReadout, SourceRead, render_annotations

OUT = HERE.parent / "scgestalt.html"


def render() -> str:
    graph = M.protocol_graph()
    barcode_reads = (
        SourceRead("Index 1 (i7)", 8, "First part of the inDrops cell barcode.", "extract"),
        SourceRead("Index 2 (i5)", 8, "Library index. The displayed example is ix1.", "demultiplex"),
        SourceRead("Read 2", 14, "Second eight-base cell barcode followed by a six-base UMI.", "extract"),
    )
    return "\n".join((
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2>From the recovered material to two sequencing libraries</h2>',
        '<p>The transcriptome branch converts fragmented RNA to the indexed '
        'expression library. The separate lineage branch retains material '
        'for array readout and recovers the indexed library before drawing '
        'concentration and size-check aliquots.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, annotations=False, first_view=(
            ("expression_library", "expression_cdna"),
            ("lineage_sequencing_stock", "lineage_nested_amplicon"),
        )),
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        '<p>The matching inDrops cell barcode connects the two libraries. '
        'The protocol uses the same indexed PCR primer pair for both libraries from one sample.</p>',
        SequencingReadout(
            "expression_library", caption="Inferred transcriptome library with printed PCR arms",
            note="NextSeq. The displayed arms come from the R1-PCR-ix1 and R2-PCR orders.",
            reads=(SourceRead("Read 1", 61, "Transcript sequence.", "include"), *barcode_reads),
        ).render_library(graph),
        SequencingReadout(
            "lineage_sequencing_stock", caption="Inferred lineage library with printed PCR arms",
            note="MiSeq. The final PCR copies both terminal arms from the retained nested amplicon.",
            reads=(SourceRead("Read 1", 250, "Lineage array amplicon.", "include"), *barcode_reads),
            after_html=('<p>A compatible Nextera Read 1 footprint on the lineage library spans the '
                        'R1-PCRix suffix and the copied GP12 arm. Its modeled extension begins '
                        'at the nine diversity bases.</p>'),
        ).render_library(graph),
        '</section>',
        '<details><summary>Source discrepancies, geometry limits and oligo provenance</summary>',
        info(M.CAVEAT), '<seq>', *oligo_rows(M.oligos()), '</seq>',
        render_annotations(graph, AnnotationSlot.INTRO),
        '</details></main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
