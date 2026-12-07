#!/usr/bin/env python3
"""Build the sparse 10x Next GEM 5' V(D)J v2 schematic."""
from __future__ import annotations

import html
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
AUDIT_TOOLS = HERE.parents[1] / "10x-chromium-single-cell-5-vdj" / "tools"
sys.path[:0] = [str(HERE), str(AUDIT_TOOLS), str(HERE.parents[1] / "lib")]

import seqprimers as sp
from chemdraw import Scene, Segment, annotation_rows, oligo, panel, protocol_graph_panels
from page import head, info, table
from vdj_common import VDJ_FORWARD
from vdj_v2 import CHEM as C, HUMAN_T_INNER, HUMAN_T_OUTER, protocol_graph

OUT = HERE.parent / "10x-5prime-vdj-v2.html"


def primer_placement(plan) -> str:
    lib = plan.library
    rows = []
    for primer in plan.primers:
        hit = sp.locate(lib, primer)
        if hit is None:
            raise ValueError(f"{primer.name} has no site")
        rows.append((html.escape(primer.role), html.escape(primer.name),
                     html.escape(", ".join(hit.covers)),
                     f"<code>{html.escape(hit.reads)}</code>&hellip;"))
    return (sp.diagram(lib, plan.primers) +
            table(("Read", "Primer", "Primer site", "First bases"), rows))


def render() -> str:
    amplicon = C.vdj_amplicon()
    lib = C.final_library()
    graph = protocol_graph()
    plan = graph.sequencing["vdj_sequencing_aliquot"]
    return "\n".join([
        head("10x Single Cell 5' V(D)J v2 chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>10x Chromium Next GEM Single Cell 5&#39; V(D)J v2</h1>',
        info('Primary source: <a href="https://www.10xgenomics.com/support">10x Genomics '
             'User Guide CG000331 Rev F</a>.'),
        '<h2>Sequencing readout</h2>',
        info('CG000331 Rev F recommends this paired-end, dual-index recipe.'),
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              plan.read_uses, plan.acquired_roles,
                              read_length_basis=plan.read_length_basis),
        '<h2>Library preparation</h2>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True),
        '<details><summary>Oligo orders and supporting molecular views</summary>',
        '<h2>Key oligos</h2><seq>',
        oligo("gel-bead barcoded TSO", C.gel_bead_segments()[:-1], three="rGrGrG-3'"),
        oligo("poly(dT) RT primer", C.polydt_segments()),
        oligo("V(D)J universal forward primer", [Segment("", VDJ_FORWARD)]),
        oligo("human T outer Mix 1 primer, representative 1 of 2",
              [Segment("", HUMAN_T_OUTER[0])]),
        oligo("human T inner Mix 2 primer, representative 1 of 2",
              [Segment("", HUMAN_T_INNER[0])]),
        oligo("TT i5 primer", C.index_p5_segments()),
        oligo("TT i7 primer", C.index_p7_segments()), '</seq>',
        '<h2>Library construction</h2>',
        '<h3>(1) Reverse-transcribe poly(A) RNA and template-switch onto the barcoded TSO</h3>',
        panel(C.capture_scene().rows(), cls="small"),
        panel(C.template_switch_scene().rows(), cls="long",
              caption="The gel-bead TSO installs the cell barcode, UMI and Read 1 handle."),
        '<h3>(2) Amplify cDNA, then enrich V(D)J with outer and inner constant-region pools</h3>',
        panel([*Scene.duplex(list(amplicon)).rows(), *annotation_rows(amplicon)], cls="long",
              caption="Both nested reactions use the universal forward primer; Rev F "
                      "Appendix p. 74 prints the human/mouse T/B reverse-primer pools. "
                      "The two human T Mix 1 and two human T Mix 2 sequences are "
                      "published; examples appear above. Their exact transcript "
                      "coordinates vary with receptor sequence."),
        '<h3>(3) Fragment, end-repair, A-tail and ligate the Read 2 adaptor</h3>',
        panel(C.adapter_scene().rows(), cls="small",
              caption="The half adaptor has a 12-base stem and 3'-T overhang."),
        '<h3>(4) Select the barcode-bearing fragment by dual-index PCR</h3>',
        panel([*Scene.duplex(list(lib)).rows(), *annotation_rows(lib)], cls="long",
              caption="Only fragments retaining the Read 1/barcode end acquire P5; Read 2 "
                      "starts at variable fragmentation points across V(D)J."),
        '</details>',
        '<details><summary>Detailed sequencing-primer placement</summary>',
        primer_placement(plan), '</details>', '</div>',
    ])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
