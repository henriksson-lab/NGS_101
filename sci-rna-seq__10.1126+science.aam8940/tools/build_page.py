#!/usr/bin/env python3
"""Build the diagram-centric sci-RNA-seq chemistry page."""
from __future__ import annotations
import html
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parents[1] / "lib"))
import sci_rna_seq as S
import seqprimers as sp
from chemdraw import oligo, protocol_graph_panels
from page import head, info, table
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "sci-rna-seq.html"


def oligos() -> str:
    rows = [oligo("Barcoded anchored oligo-dT RT primer", S.rt_primer()),
            oligo("Indexed P5 PCR primer", S.p5_primer()),
            oligo("Indexed P7 PCR primer", S.p7_primer())]
    return "<h2>Key oligos</h2>\n<seq>\n" + "\n".join(rows) + "\n</seq>"


def sequencing(graph) -> str:
    plan = graph.sequencing["nextseq_library"]
    lib = graph.materials["nextseq_library"].state
    rows = []
    for primer in plan.primers:
        hit = sp.locate(lib, primer)
        rows.append((html.escape(primer.role), html.escape(primer.name),
                     html.escape(", ".join(hit.covers)),
                     f"<code>{html.escape(hit.reads)}</code>&hellip;"))
    return f"""<h2>Read layout</h2>
{sp.read_content_table(lib, plan.primers, plan.read_lengths, read_uses=plan.read_uses,
                       acquired_roles=plan.acquired_roles)}
<h3>Read 1 barcode layout</h3>{table(("Cycles", "Content"), S.read1_layout(), scroll=False)}
<details><summary>Sequencing-primer placement</summary>
{sp.diagram(lib, plan.primers)}
{table(("Read", "Primer", "Primer site", "First bases"), rows)}
</details>"""


def main() -> None:
    graph = S.protocol_graph()
    page=assemble_page(graph, [head("sci-RNA-seq library chemistry"),
        '<div class="wrap" data-protocol-complete="true">',
        '<h1>sci-RNA-seq &mdash; two-level combinatorial indexing of fixed cells</h1>',
        info('Defining source: <a href="https://doi.org/10.1126/science.aam8940">Cao et al., <i>Science</i> (2017)</a>. '
             'The displayed implementation follows the original <a href="https://doi.org/10.1101/104844">2017 preprint Methods</a>, '
             'which print the RT/PCR primer templates and NextSeq 18/10/10/52 run. The final Science supplement has not yet been recovered, '
             'so final-version comparison remains an open source-review task. The original <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE98561">GEO annotations</a> supply experiment-specific RT barcode lists; the displayed index placeholders leave individual well assignments unselected. '
             'The RT barcode and PCR-well i5/i7 pair jointly identify a cell; barcode collisions remain possible. '
             'INFERRED — the selected RT-handle/s7 path uses the canonical Nextera mosaic end and a 9-base Tn5 stagger. The initial 75 °C hold is shown filling that gap and copying the transferred arm. The released commercial TDE1 assembly remains unassigned. '
             'This page models the two-level branch. The final article also tests a third level with indexed Tn5; '
             'that branch differs from the later 2019 sci-RNA-seq3 ligation workflow.'),
        AnnotationSlot.INTRO, sequencing(graph),
        '<h2>From the sorted cDNA to the sequenced library</h2>',
        info('The first-strand RT primer supplies the UMI and RT barcode before cells '
             'are pooled and sorted. The opening state retains those features. Later '
             'index PCR adds the two PCR-well indexes.'),
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("library", "sorted_cdna"),)),
        AnnotationSlot.AFTER_WORKFLOW,
        '<details><summary>Oligo orders</summary>', oligos(), '</details></div>'])
    OUT.write_text(page,encoding="utf-8"); print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__": main()
