#!/usr/bin/env python3
"""Build the diagram-centric paper-described PIP-seq page."""
from __future__ import annotations

import html
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import nextera as nx
import pip_seq as P
import seqprimers as sp
from chemdraw import duplex_rows, oligo, panel, protocol_graph_panels
from page import head, info, table
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "pip-seq.html"


def oligos() -> str:
    rows = [
        oligo("Paper-described bead oligo", list(P.bead_oligo()), mods="/5Acryd/"),
        oligo("PIPS template-switching oligo", P.tso_oligo()),
        oligo("PIPS WTA primer", [P.seg("SMART handle", P.rt.SMART_HANDLE, "tso")]),
        oligo("PIPs P5 library primer", [P.seg("P5", P.il.P5, "p5"),
                                          P.seg("spacer", P.P5_SPACER),
                                          P.seg("SMART handle", P.rt.SMART_HANDLE, "tso")], three="*A*C-3'"),
        oligo("N7xx library-PCR primer", [P.seg("P7", P.il.P7, "p7"),
                                           P.seg("i7", "N" * 8, "cbc", placeholder=True),
                                           P.seg("s7", nx.S7, "s7")]),
    ]
    return "<h2>Key oligos</h2><seq>" + "".join(rows) + "</seq>"


def sequencing(graph) -> str:
    plan = graph.sequencing['loaded_pool']
    lib = plan.library
    rows = []
    for primer in plan.primers:
        hit = sp.locate(lib, primer)
        rows.append((html.escape(primer.role), html.escape(primer.name),
                     html.escape(", ".join(hit.covers)),
                     f"<code>{html.escape(hit.reads)}</code>&hellip;"))
    return f'''{sp.diagram(lib, plan.primers)}
{table(("Read", "Primer", "Primer site", "First bases"), rows)}'''


def render() -> str:
    graph = P.protocol_graph()
    plan = graph.sequencing["loaded_pool"]
    return assemble_page(graph, (
        head("PIP-seq library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>PIP-seq &mdash; particle-templated single-cell RNA sequencing</h1>',
        info('Defining source: <a href="https://doi.org/10.1038/s41587-023-01685-z">Clark et al., <i>Nature Biotechnology</i> (2023)</a>.'),
        '<p class="research-notes"><a href="01_pip-seq.html">Research notes</a></p>',
        AnnotationSlot.INTRO,
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles),
        panel(duplex_rows(plan.library, label="compatible library"), cls="long",
              caption="INFERRED — a compatible prototype library with a vendor N701 example. "
                      "The paper does not print the barcode blocks, their splints or the N70x member per library."),
        '<p>The prototype route uses NextSeq 2000. Read 1 measures the bead-derived '
        'identifier and 12-base UMI. Read 2 measures transcript cDNA. Supplementary Table 6 '
        'gives read lengths for named libraries; it does not state cycle settings for this '
        'prototype preparation.</p>',
        '<h2>From the recovered bead primer to the 3′ library</h2>',
        '<p>After the droplets break, the recovered bead primer is extended in bulk. '
        'Template switching adds the distal SMART handle. The same WTA primer supplies '
        'both amplicon ends. The regional Nextera fragment carries the bead-derived '
        'identifier and UMI. The printed P5 primer has one checked contact on this '
        'fragment. The N70x contact is shown on a copied bead-end reference.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("switched_cdna", "released_rna"),
            ("wta_cdna", "switched_cdna"),
            ("tagged_cdna", "purified_wta"),
            ("library", "neutralized_tagged_cdna"),
        )),
        AnnotationSlot.AFTER_WORKFLOW,
        '<details><summary>Prototype oligo orders and compatible sequencing primer sites</summary>',
        oligos(), sequencing(graph), '</details></div>',
    ), collapse_detail_views=True)


def main() -> None:
    page = render()
    OUT.write_text(page, encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
