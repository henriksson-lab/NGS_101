#!/usr/bin/env python3
"""Build the diagram-centric scifi-RNA-seq chemistry page."""
from __future__ import annotations

import html
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import nextera as nx
import scifi_rna as S
import seqprimers as sp
from chemdraw import duplex_rows, oligo, panel, protocol_graph_panels
from page import head, info, table
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "scifi-rna-seq.html"


def oligos() -> str:
    rows = [
        oligo("Round-1 barcoded RT primer", S.rt_primer(), mods="/5Phos/"),
        oligo("10x scATAC gel-bead oligo", S.bead_oligo(), five="bead-|-5'-"),
        oligo("Bridge oligo", S.bridge_oligo(), three="-[ddC]-3'"),
        oligo("Template-switching oligo", S.tso_oligo()),
        oligo("TSO_enrichment_primer", [S.seg("SMART handle", S.rt.SMART_HANDLE, "tso")]),
        oligo("Partial-P5", [S.seg("partial P5", S.PARTIAL_P5, "p5")]),
        oligo("i7-only Tn5 adaptor (Tn5-bottom_Read2N)", [S.seg("s7", nx.S7, "s7"),
                                                          S.seg("mosaic end", nx.ME, "me")]),
        oligo("Tn5-top_ME", [S.seg("mosaic end reverse complement", nx.ME_RC, "me")],
              mods="/5Phos/"),
        oligo("Indexed P7 primer (P7-001 to P7-016)", list(S.indexed_p7_primer())),
    ]
    return "<h2>Key oligos</h2><seq>" + "".join(rows) + "</seq>"


def sequencing(plan) -> str:
    lib = plan.library
    rows = []
    for primer in plan.primers:
        hit = sp.locate(lib, primer)
        rows.append((html.escape(primer.role), html.escape(primer.name),
                     html.escape(", ".join(hit.covers)),
                     f"<code>{html.escape(hit.reads)}</code>&hellip;"))
    return f'''<h2>Sequencing readout</h2>
{info('NovaSeq layout: Read 1 21 cycles; Index 1 8; Index 2 16; Read 2 78. Read 1 carries the plate barcode and UMI; Index 2 carries the bead barcode. Index 1 identifies experiments when they are multiplexed. The 78 Read 2 cycles describe raw acquisition before poly(A) trimming during alignment.')}
{sp.read_content_table(lib, plan.primers, plan.read_lengths, plan.read_uses, plan.acquired_roles)}
{panel(duplex_rows(lib, label="NovaSeq library"), cls="long",
       caption="The plate barcode and UMI enter Read 1. The bead barcode is in Index 2.")}
<p>Extended Data Figure 3a shows a separate NextSeq 500 recipe with a custom
Index 2 primer and a 47-cycle transcript Read 2. The table shows the NovaSeq run.</p>
<details><summary>Primer sites and Read 1 cycle positions</summary>
{sp.diagram(lib, plan.primers)}
{table(("Read", "Primer", "Primer site", "First bases"), rows)}
{table(("Cycles", "Content"), S.read1_layout(), scroll=False)}
</details>'''


def main() -> None:
    graph = S.protocol_graph()
    page = assemble_page(graph, (
        head("scifi-RNA-seq library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>scifi-RNA-seq &mdash; combinatorial fluidic indexing</h1>',
        info('Defining source: <a href="https://doi.org/10.1038/s41592-021-01153-z">'
             'Datlinger et al., Nature Methods (2021)</a>.'),
        '<p><a href="01_scifi-rna-seq.html">Research notes</a></p>',
        sequencing(graph.sequencing["submitted_novaseq_pool"]),
        '<h2>From the first plate barcode to the two-level library</h2>',
        '<p>The RT primer adds the plate barcode and UMI. Bridge-mediated '
        'ligation adds a bead barcode in droplets. Template switching and '
        'preamplification make cDNA for i7-only tagmentation. Final PCR selects '
        'fragments carrying the bead end and adds the P7 experiment index.</p>',
        '<p>The published oligo workbook switches its P7 index orientation '
        'convention halfway through the primer series. The library displays '
        'the printed P7-001 primer.</p>',
        protocol_graph_panels(
            graph, cls="long", collapse_precursors=True,
            first_view=(("first_strand", "fixed_cells"),
                        ("switched_cdna", "productive_droplets"),
                        ("selected_tagmented", "amplified_cdna"),
                        ("library", "library_pcr_aliquot")),
        ),
        '<details><summary>Oligo orders and published differences</summary>',
        info('Extended Data Figure 3a supplies the gel-bead oligo drawing. '
             'The enrichment model keeps the template-switch register symbolic.'),
        AnnotationSlot.INTRO, oligos(), '</details></div>',
    ))
    OUT.write_text(page, encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
