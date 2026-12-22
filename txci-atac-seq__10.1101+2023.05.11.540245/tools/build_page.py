#!/usr/bin/env python3
"""Build the diagram-centric txci-ATAC-seq page."""
from __future__ import annotations

import html
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import txci_atac as T
import seqprimers as sp
from chemdraw import oligo, panel, protocol_graph_panels
from page import head, info, table
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations

OUT = HERE.parent / "txci-atac-seq.html"


def render() -> str:
    graph = T.protocol_graph()
    plan = graph.sequencing["library"]
    lib = plan.library
    landings = [(html.escape(p.role), html.escape(p.name),
                 html.escape(", ".join(hit.covers)),
                 f"<code>{html.escape(hit.reads)}</code>&hellip;")
                for p, hit in T.primer_landings(lib, plan.primers)]
    oligos = "\n".join([
        oligo("Tn5ME-A", T.tn5_a()),
        oligo("Tn5ME-B (one representative barcode)", T.tn5_b()),
        oligo("Tn5ME-B as printed (Table S4)", T.tn5_b_template()),
        oligo("Tn5MErev", T.tn5_bottom(), mods="/5Phos/"),
        oligo("10x bead oligo", T.bead_oligo()),
        oligo("Short SBS", [T.seg("partial TruSeq Read 2", T.SHORT_SBS, "r2")]),
        oligo("SI-PCR Primer B (CG000209 Rev D)", [T.seg("Partial P5", T.SI_PCR_FORWARD, "p5")]),
        oligo("P7.S701", T.p7_primer()),
    ])
    return "\n".join([
        head("txci-ATAC-seq library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>txci-ATAC-seq</h1>',
        info('Defining source: <a href="https://doi.org/10.1186/s13059-023-03150-1">Zhang et al., <i>Genome Biology</i> (2024)</a>; first described in the linked preprint.'),
        '<h2>Sequencing readout</h2>',
        '<p>Read 1 maps accessible genomic DNA. Read 2 starts with the eight-base '
        'Tn5 well barcode, passes through the mosaic end and reaches DNA at cycle '
        '28. The i5 read supplies the 16-base GEM barcode. Together those two '
        'barcodes distinguish nuclei sharing a GEM. The i7 read identifies the sample.</p>',
        sp.read_content_table(lib, plan.primers, plan.read_lengths, plan.read_uses,
            acquired_roles=plan.required_roles, unplaced_reads=plan.unplaced_reads,
            acquisition_unspecified=plan.acquisition_unspecified,
            unassigned_roles=plan.unassigned_roles, read_length_basis=plan.read_length_basis),
        sp.diagram(lib, plan.primers, caption="Representative indexed A/B duplex"),
        '<p>The table gives the authors’ recommended cycles. The reported lung and '
        'liver run used 10 i7 cycles for a co-pooled bulk library; txci’s i7 tag occupies '
        'eight bases.</p>',
        '<h2>How the reads are built</h2>',
        '<p>Indexed tagmentation installs the Tn5 well barcode. Adaptor A '
        'supplies the s5 end where the bead oligo adds the GEM barcode after gap '
        'fill. PCR adds the sample index before final size selection. The cited '
        '10x Rev D guide prints the bead oligo and forward index-PCR primer; with the '
        'published Short SBS and P7.S701 primers they define both PCRs on the A/B fragment.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("tagged_a", "tn5_well_a"),
                                          ("gem_barcoded", "productive_gems"),
                                          ("amplified_library", "gem_cleaned"),
                                          ("size_selected", "amplified_library"))),
        '<details><summary>Run variants and Read 2 positions</summary>',
        table(("Cycles", "Content"), T.read2_layout(), scroll=False),
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '</details>',
        '<details><summary>Oligo orders and molecular reference diagrams</summary>',
        '<seq>', oligos, '</seq>',
        panel(T.transposome_scene("A").rows(), cls="small",
              caption="Adaptor A supplies the s5 end recognized by the 10x bead oligo."),
        panel(T.transposome_scene("B").rows(), cls="small",
              caption="Adaptor B supplies a plate barcode and the partial TruSeq Read 2 site."),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        table(("Read", "Standard primer", "Primer site", "First bases"), landings),
        '</details>',
        '</div>'
    ])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
