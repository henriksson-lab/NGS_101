#!/usr/bin/env python3
"""Build the diagram-centric scDNase-seq chemistry page."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import scdnase_seq as S
from chemdraw import Scene, oligo, panel, annotation_rows, protocol_graph_panels
from page import head, info
from protocol_views import PrimerBindingSection

OUT = HERE.parent / "scdnase-seq.html"


def sequencing(graph) -> str:
    return PrimerBindingSection(
        terminal="library",
        title="Sequencing",
        heading="Reference Multiplexing-kit primer sites",
    ).render(graph)


def render() -> str:
    lib = S.final_library()
    graph = S.protocol_graph()
    return "\n".join([
        head("scDNase-seq library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>scDNase-seq (Pico-Seq) &mdash; DNase-accessible DNA from one cell</h1>',
        info('Defining source: <a href="https://doi.org/10.1038/nature15740">Jin et al., <i>Nature</i> (2015)</a>.'),
        info('The paper’s cited library method identifies Illumina Multiplexing Sample Prep Oligonucleotide Kit ref. 1005709. The displayed obsolete six-base single-index oligos are the corresponding vendor-published set, which includes an i7 sample index. Study run index acquisition is unassigned.'),
        '<h2>Sequencing readout</h2>',
        '<p>Reads map DNase-accessible genomic DNA. The reference library '
        'encodes a six-base i7 cell index. Its acquisition remains unassigned.</p>',
        info(graph.sequencing["library"].limitation),
        '<details><summary>Conditional sequencing primer sites</summary>',
        sequencing(graph), '</details>',
        '<h2>Library preparation</h2>', protocol_graph_panels(graph, cls="long", annotations=True),
        '<details><summary>Full oligo orders and supporting molecular views</summary>',
        '<seq>',
        oligo("Y-adapter, 3'-T strand", S.adapter_bottom()),
        oligo("Y-adapter, phosphorylated strand", S.adapter_top(), mods="/5Phos/"),
        oligo("PCR Primer 1.0", S.p5_primer()),
        oligo("indexed multiplexing primer", S.indexed_p7_primer()),
        '</seq>',
        info('Original Methods: the graph includes30ng circular plasmid carrier, stop buffer/proteinase K, phenol–chloroform/ethanol recovery,6-cycle index PCR,160–300bp E-gel selection,22-cycle P5/P7 PCR and a second160–300bp E-gel selection. The carrier-derived background remains unresolved; only a representative genomic library is drawn.'),
        info('INFERRED — the dA-tail substrate follows from the cited kit adapter end. The obsolete vendor indexed primer has only13 Read2-side bases (GTGACTGGAGTTC); the initial extension route and exact assay mixture are unresolved. The companion views show conditional matches for Primer 1.0 and the second-round P5/P7 reference. The second-round physical P5/P7 primer sequences are also unassigned.'),
        '<h3>(1) Digest one lysed cell with DNase I</h3>',
        panel(S.digested_fragment_scene().rows(), cls="small",
              caption="DNase I releases short fragments from accessible genomic DNA; circular carrier DNA is added before purification."),
        '<h3>(2) INFERRED &mdash; end-repair and add one 3-prime A at each end</h3>',
        panel(graph.materials["a_tailed_fragments"].state.rows(), cls="small",
              caption="INFERRED — the dA tail provides the substrate for the kit's 3'-T adapter."),
        '<h3>(3) Ligate the forked Multiplexing adapter</h3>',
        panel(S.adapter_scene().rows(), cls="small",
              caption="The two kit oligos form a 12-bp stem and leave a 3'-T ligation overhang."),
        '<h3>(4) Index-amplify, size-select, then amplify with P5 and P7</h3>',
        panel([*Scene.duplex(list(lib), label="library").rows(), *annotation_rows(lib)],
              cls="small", caption="PCR-completed scDNase-seq library, P5 to P7'. The six-base i7 sample index identifies the cell."),
        '</details></div>',
    ])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
