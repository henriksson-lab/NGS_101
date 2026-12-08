#!/usr/bin/env python3
"""Build the sparse itChIP-seq custom-Nextera chemistry page."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import itchip as I
import seqprimers as sp
from chemdraw import oligo, protocol_graph_panels
from page import head, info
from protocol_views import PrimerBindingSection

OUT = HERE.parent / "itchip-seq.html"


def key_oligos() -> str:
    return ("<h2>Key oligos</h2><seq>" +
            oligo("representative T5-1 transposon", I.t5_segments()) +
            oligo("representative T7-1 transposon", I.t7_segments()) +
            oligo("common annealing primer", [I.seg("ME'", I.COMMON_ANNEALING, "me")],
                  mods="/5Phos/") +
            oligo("i5-N501 PCR primer", I.indexed_p5_segments()) +
            oligo("i7-N701 PCR primer", I.indexed_p7_segments()) + "</seq>")


def render() -> str:
    graph = I.protocol_graph()
    plan = graph.sequencing["lane_stock"]
    return "\n".join([
        head("itChIP-seq library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>itChIP-seq &mdash; barcoded tagmentation before pooled ChIP</h1>',
        info('Defining source: <a href="https://doi.org/10.1038/s41556-019-0383-5">'
             'Ai et al., <i>Nature Cell Biology</i> (2019)</a>.'),
        '<p>The genomic mates locate DNA recovered by ChIP. The two index reads '
        'assign each fragment to its tagmentation and PCR wells.</p>',
        '<section id="sequencing-readout"><h2>Sequencing readout</h2>',
        '<p>For the custom HiSeq 2500 Nextera recipe, Read 1 and Read 2 enter the genomic '
        'insert from the T5 and T7 ends, respectively. Index 1 reads T7, the 27-base '
        'connector and i7. Index 2 reads i5, the 21-base connector and T5.</p>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              plan.read_uses, plan.acquired_roles,
                              read_length_basis=plan.read_length_basis),
        sp.diagram(plan.library, plan.primers, "Representative custom Nextera duplex. "
                   "T5/T7 mark the tagmentation well, and i5/i7 identify the PCR well."),
        '<p>The <a href="https://protocolexchange.researchsquare.com/article/pex-555/v1.pdf">'
        'authors’ bench protocol</a> distinguishes the 69/43/37/69 custom run from '
        'the separate TruSeq paired-end 150 bp route. The journal reporting summary '
        'gives paired-end 150 bp without a route-specific index mask.</p>',
        '</section>',
        '<h2>Retained molecular route</h2>',
        '<p>Tagmentation attaches T5 and T7 before pooling. Immunoprecipitation then '
        'selects target-associated chromatin from the pool. Gap filling and indexed '
        'PCR complete the library, and size selection determines which fragments '
        'enter sequencing.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("selected_chromatin", "chromatin"),
                                          ("amplified", "selected_chromatin"),
                                          ("library", "amplified"))),
        '<details><summary>Primer-site calculations and source scope</summary>',
        '<p>Supplementary Table 1 and Supplementary Fig. 4 cover the custom Nextera '
        'design. Table 1 provides the PCR primers. The authors’ bench protocol '
        'provides the PCR, cleanup and sequencing recipe for this route.</p>',
        PrimerBindingSection("lane_stock", "Sequencing primer contacts",
                             "Calculated primer contacts", show_read_content=False).render(graph),
        '</details>',
        '<details><summary>Oligo orders</summary>', key_oligos(), '</details>',
        '</div>',
    ])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
