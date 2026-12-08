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
from chemdraw import duplex_rows, oligo, panel, protocol_graph_panels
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
    lib = plan.library
    rows = []
    for primer in plan.primers:
        hit = sp.locate(lib, primer)
        rows.append((html.escape(primer.role), html.escape(primer.name),
                     html.escape(", ".join(hit.covers)),
                     f"<code>{html.escape(hit.reads)}</code>&hellip;"))
    unpaired = tuple(segment.name + "'" for segment in lib if segment.is_role_token())
    return f"""<h2 id="sequencing-readout">Sequencing readout</h2>
<p>Read 1 gives the 8-base UMI and 10-base RT-well barcode. The two PCR indexes
identify the downstream well. Read 2 gives the transcript-derived insert.</p>
{sp.read_content_table(lib, plan.primers, plan.read_lengths, read_uses=plan.read_uses,
                       acquired_roles=plan.acquired_roles)}
{panel(duplex_rows(lib, label="library", unpaired=unpaired),
       caption="Two-level library with inferred tagmented end and unselected barcode members")}
<details><summary>Read 1 cycle positions and sequencing-primer placement</summary>
<h3>Read 1 barcode layout</h3>{table(("Cycles", "Content"), S.read1_layout(), scroll=False)}
{sp.diagram(lib, plan.primers)}
{table(("Read", "Primer", "Primer site", "First bases"), rows)}
</details>"""


def main() -> None:
    graph = S.protocol_graph()
    page=assemble_page(graph, [head("sci-RNA-seq library chemistry"),
        '<div class="wrap" data-protocol-complete="true">',
        '<h1>sci-RNA-seq &mdash; two-level combinatorial indexing of fixed cells</h1>',
        info('Defining source: <a href="https://doi.org/10.1126/science.aam8940">Cao et al., '
             '<i>Science</i> (2017)</a>. This page shows the original two-level design.'),
        '<p class="research-notes"><a href="01_sci-rna-seq.html">Research notes</a></p>',
        sequencing(graph),
        '<p>The displayed read recipe and oligos follow the '
        '<a href="https://doi.org/10.1101/104844">2017 preprint Methods</a>. '
        'The final article also lists a lysis step before PCR. Its detailed supplement '
        'remains unavailable for comparison.</p>',
        '<h2>How the transcript acquires two levels of cell identity</h2>',
        info('The RT primer adds the UMI and RT-well barcode before cells are pooled '
             'and sorted. Tagmentation adds the other sequencing end to the copied cDNA. '
             'Later PCR adds the two indexes that identify the PCR well.'),
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("first_strand", "fixed_cells"),
                                          ("selected_tagmented", "sorted_cdna"),
                                          ("pcr_products", "transferred_tagmented"))),
        AnnotationSlot.AFTER_WORKFLOW,
        '<details><summary>Oligo orders and source limits</summary>',
        AnnotationSlot.INTRO, oligos(),
        info('The <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE98561">study GEO annotations</a> '
             'supply RT barcode lists. Individual well assignments remain unselected and barcodes can collide. '
             'The selected RT-handle/s7 path uses an inferred canonical Nextera mosaic end and a nine-base '
             'stagger. The commercial TDE1 assembly remains unassigned. The final article also tests '
             'an indexed-Tn5 third level, separate from the 2019 sci-RNA-seq3 ligation route.'),
        '</details></div>'], collapse_detail_views=True)
    OUT.write_text(page,encoding="utf-8"); print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__": main()
