#!/usr/bin/env python3
"""Build the diagram-centric HyDrop-RNA chemistry page."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import hydrop_rna as H
import seqprimers as sp
from chemdraw import annotation_rows, oligo, panel, protocol_graph_panels, strand_row
from page import head, info

OUT = HERE.parent / "hydrop-rna.html"


def oligos() -> str:
    rows = [
        oligo("Final split-pool-barcoded RNA bead oligo", list(H.bead_oligo()),
              mods="/5Acryd//iThioMC6-D/"),
        oligo("Template-switching oligo", H.tso_oligo()),
        oligo("TSO-P cDNA-PCR primer", [H.seg("SMART handle", H.TSO_P, "tso")]),
        oligo("HYi5_TruSeq library-PCR primer", H.hyi5_primer()),
        oligo("HYi7 library-PCR primer", H.hyi7_primer(),
              mods="last two bonds are phosphorothioate"),
    ]
    return "<h2>Key oligos</h2><seq>" + "".join(rows) + "</seq>"


def construction(graph) -> str:
    return ('<h2>Library construction</h2>\n'
            + info('The published HyDrop-RNA Methods carry forward the final AMPure eluate '
                   'for sequencing. The later author protocol, HyDrop-RNA v1.0, version 5, '
                   'section 7.7, describes Qubit and Bioanalyzer QC on that library. '
                   'The study-specific QC allocations and measurements remain unknown.')
            + info("The opening cDNA inherits three split-pool cell-barcode blocks and an "
                   "eight-base UMI from the released bead primer. The preceding template "
                   "switch supplies the distal SMART handle. Bead synthesis and these copying "
                   "events are shown in the full preparation.")
            + protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                                    first_view=(("loaded_library", "switched_cdna"),)))


def sequencing(graph) -> str:
    plan = graph.sequencing['loaded_library']
    return "\n".join([
        '<h2>Read layout</h2>',
        info('Read 1 contains 50 bases of cDNA. Both sample indexes use ten cycles. '
             'Read 2 uses 58 cycles for the three cell barcode blocks, two linkers and UMI.'),
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              read_uses=plan.read_uses, acquired_roles=plan.acquired_roles),
        '<details><summary>Sequencing-primer placement</summary>',
        sp.diagram(plan.library, plan.primers),
        '</details>',
    ])


def main() -> None:
    graph = H.protocol_graph()
    page = "\n".join([head("HyDrop-RNA library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>HyDrop-RNA &mdash; droplet single-cell RNA sequencing</h1>',
        info('Defining source: <a href="https://doi.org/10.7554/eLife.73971">De Rop et al., <i>eLife</i> (2022)</a>.'),
        info('Published caption error: the defining article Figure 7 heading says HyDrop-ATAC, while its caption body and section describe poly(dT), TSO and RNA. This page follows the RNA description and Methods, not that heading.'),
        sequencing(graph), construction(graph),
        '<details><summary>Oligo orders</summary>', oligos(), '</details></div>'])
    OUT.write_text(page, encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
