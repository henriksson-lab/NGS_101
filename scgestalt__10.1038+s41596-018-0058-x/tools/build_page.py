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
from protocol_views import render_annotations

OUT = HERE.parent / "scgestalt.html"


def render() -> str:
    graph = M.protocol_graph()
    expression = graph.materials["expression_library"]
    lineage = graph.materials["lineage_sequencing_stock"]
    return "\n".join((
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The transcriptome library uses 61 cycles of Read 1 for the '
        'transcript sequence. The lineage library uses 250 cycles of Read 1 '
        'for the lineage array. Both runs use the eight-cycle Index 1 for the '
        'first part of the inDrops cell barcode and the eight-cycle Index 2 '
        'for the library index. Read 2 carries the second eight-base part of '
        'the cell barcode, then a six-base UMI. The shared cell barcode '
        'connects the two outputs.</p>',
        panel(expression.state.rows(), cls="long", caption="Transcriptome library regions"),
        panel(lineage.state.rows(), cls="long", caption="Lineage library regions"),
        '<p>The read assignments are reported directly. The full inDrops '
        'adapter structure and sequencing-primer landing sites remain open.</p>',
        '<h2>From the recovered material to two sequencing libraries</h2>',
        '<p>The transcriptome branch converts fragmented RNA to the indexed '
        'expression library. The separate lineage branch retains material '
        'for array readout and recovers the indexed library before drawing '
        'concentration and size-check aliquots.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, annotations=False, first_view=(
            ("expression_library", "expression_cdna"),
            ("pcr2_cleanup_eluate", "lineage_short_amplicon"),
            ("final_cleanup_eluate", "lineage_library"),
        )),
        '<details><summary>Read table</summary>',
        sp.read_spec_table(M.READ_SPECS),
        '</details>',
        '<details><summary>Source discrepancies, geometry limits and oligo provenance</summary>',
        info(M.CAVEAT), '<seq>', *oligo_rows(M.oligos()), '</seq>',
        render_annotations(graph, AnnotationSlot.INTRO),
        '</details></main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
