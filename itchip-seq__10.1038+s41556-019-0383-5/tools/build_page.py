#!/usr/bin/env python3
"""Build the sparse itChIP-seq custom-Nextera chemistry page."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import itchip as I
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
    return "\n".join([
        head("itChIP-seq library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>itChIP-seq &mdash; barcoded tagmentation before pooled ChIP</h1>',
        info('Defining source: <a href="https://doi.org/10.1038/s41556-019-0383-5">'
             'Ai et al., <i>Nature Cell Biology</i> (2019)</a>.'),
        '<div class="caveat"><b>Source boundary.</b> This page follows the custom-Nextera '
        'library documented by Supplementary Table 1 and Supplementary Fig. 4. The exact '
        'PCR primers come from Table 1, and the <a href="https://protocolexchange.researchsquare.com/article/pex-555/v1.pdf">'
        'authors’ bench protocol</a> specifies PCR, cleanup and the HiSeq 2500 recipe for this route. '
        'The journal reporting summary gives paired-end 150 bp without a route-specific index mask. '
        'The page uses the bench protocol’s explicitly identified custom Nextera recipe.</div>',
        PrimerBindingSection(
            "lane_stock", "Sequencing", "Final library and read layout",
            intro_html="Read 1 and Read 2 start in the genomic insert. Index 1 reads the "
                       "T7 barcode and connector before i7. Index 2 reads i5 and its "
                       "connector before T5. These index reads carry the cell and PCR "
                       "identifiers for demultiplexing. The separate TruSeq route uses paired-end 150 bp reads.",
        ).render(graph),
        '<h2>Library preparation</h2>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("library", "chromatin"),)),
        '<details><summary>Oligo orders</summary>', key_oligos(), '</details>',
        '</div>',
    ])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
