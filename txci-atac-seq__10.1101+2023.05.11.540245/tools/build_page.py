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
from chemdraw import Scene, annotation_rows, oligo, panel, protocol_graph_panels
from page import head, info, table
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations

OUT = HERE.parent / "txci-atac-seq.html"


def render() -> str:
    graph = T.protocol_graph()
    plan = graph.sequencing["library"]
    lib = plan.library
    duplex = Scene.duplex(list(lib), label="library")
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
        oligo("P7.S701", T.p7_primer()),
    ])
    return "\n".join([
        head("txci-ATAC-seq library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>txci-ATAC-seq</h1>',
        info('Defining source: <a href="https://doi.org/10.1186/s13059-023-03150-1">Zhang et al., <i>Genome Biology</i> (2024)</a>; first described in the linked preprint.'),
        '<div class="caveat"><b>10x kit boundary.</b> The paper publishes the custom Tn5 and i7 oligos, but not the stock gel-bead oligo. Its dotted P5&ndash;GEM&ndash;s5 structure follows the secondary reconstruction pending the cited 10x/protocols.io source.</div>',
        '<h2>Indexed transposomes</h2>',
        panel(T.transposome_scene("A").rows(), cls="small", caption="Adaptor A supplies the s5 end recognized by the 10x bead oligo."),
        panel(T.transposome_scene("B").rows(), cls="small", caption="Adaptor B supplies one plate barcode and the partial TruSeq Read 2 site."),
        '<h2>Key oligos</h2>', '<seq>', oligos, '</seq>',
        '<h2>Reaction workflow</h2>', protocol_graph_panels(graph, cls="long"), render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '<h2>Molecular details</h2>',
        '<h3>(1) Pre-index nuclei in a 96-well Tn5 plate</h3>',
        info('Each well has one 8-nt Tn5 barcode. 20,000 nuclei per well are tagmented at 37 &deg;C for 1 h and chilled on ice without a stop buffer; nuclei are then pooled, washed in TMG and overloaded (100,000&ndash;200,000 per lane) into the Chromium ATAC workflow.'),
        '<h3>(2) Add GEM barcode and suppress barcode swapping</h3>',
        info('The P5&ndash;GEM barcode&ndash;s5 bead oligo primes the A end. Short SBS (5 &micro;M in the loading buffer) primes the B end, making amplification exponential within each droplet: 72 &deg;C 5 min, 98 &deg;C 30 s, then 8 cycles. Optionally 10% of the GEMs are taken for a QC library before cleanup.'),
        '<h3>(3) Add the lane index and flow-cell ends</h3>',
        panel([*duplex.rows(), *annotation_rows(lib)], cls="small", caption="INFERRED — final library, P5 to P7\'. Only the dotted 10x bead-derived end remains source-unresolved; the custom Tn5 and i7 regions are published."),
        '<h2>Sequencing</h2>',
        info('The table shows the authors\' standalone run-sheet settings. Standard Illumina primer mixes are used.'),
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        sp.diagram(lib, plan.primers),
        table(("Read", "Standard primer", "Primer site", "First bases"), landings),
        '<h3>Read 2 before genomic DNA</h3>',
        table(("Cycles", "Content"), T.read2_layout(), scroll=False),
        sp.read_content_table(lib, plan.primers, plan.read_lengths, plan.read_uses,
            acquired_roles=plan.required_roles, unplaced_reads=plan.unplaced_reads,
            acquisition_unspecified=plan.acquisition_unspecified,
            unassigned_roles=plan.unassigned_roles, read_length_basis=plan.read_length_basis),
        '</div>'
    ])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
