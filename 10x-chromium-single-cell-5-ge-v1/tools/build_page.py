#!/usr/bin/env python3
"""Build the 10x Chromium 5′ Gene Expression v1 chemistry page."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import seqprimers as sp
import tenx_5p_v1 as V
from chemdraw import Segment, oligo, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import PrimerBindingSection, render_annotations

OUT = HERE.parent / "10x-5prime-v1.html"


def orders():
    return "".join((
        oligo("barcoded gel-bead TSO", V.bead_tso(), mods="bead; 3′ rGrGrG"),
        oligo("Poly-dT RT Primer PN-2000007", V.rt_primer()),
        oligo("cDNA Primer Mix PN-220106 forward", [Segment("Partial Read 1", V.CDNA_FORWARD, "r1")]),
        oligo("cDNA Primer Mix PN-220106 reverse (Table 2B)", [Segment("Non-Poly(dT)", V.CDNA_REVERSE, "tso")]),
        oligo("Adaptor (Read 2) PN-220026 top", V.adapter_top()),
        oligo("Adaptor (Read 2) PN-220026 short strand", V.adapter_bottom()),
        oligo("Sample Index PCR Primer PN-220111", [Segment("P5 – Partial Read 1", V.INDEX_FORWARD, "p5")]),
        oligo("Sample Index PCR Primer PN-220103", [
            Segment("P7", V.INDEX_REVERSE[:24], "p7"),
            Segment("sample index", "N" * 8, "cbc", placeholder=True),
            Segment("Partial Read 2", V.INDEX_REVERSE[32:], "r2"),
        ]),
    ))


def render():
    graph = V.protocol_graph()
    plan = graph.sequencing["library"]
    return "\n".join((
        head("10x Chromium 5′ Gene Expression v1 chemistry"),
        '<div class="wrap" data-protocol-complete="true">',
        '<h1>10x Chromium Single Cell 5′ Gene Expression v1</h1>',
        info('10x Genomics <a href="https://www.10xgenomics.com/support">Technical Note CG000109 Rev D</a>, Table 2B and Figure 2. '
             'The technical note supplies the oligos and products. Reaction conditions in the corresponding user-guide revision remain unverified.'),
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>Sequencing readout</h2>',
        info("The recommended Read 1 covers the 16-base cell barcode and 10-base UMI. It ends "
             "before the fixed template-switch spacer. Index 1 identifies the library, and "
             "Read 2 starts at the opposite end of the cDNA."),
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              acquisition_unspecified=plan.acquisition_unspecified,
                              read_length_basis=plan.read_length_basis),
        '<details><summary>Final library and primer positions</summary>',
        PrimerBindingSection("library", "Final library", "Primer positions",
                             show_read_content=False).render(graph),
        '</details>',
        '<h2>From recovered barcoded cDNA to the Gene Expression library</h2>',
        info("During template switching in the GEM, the gel-bead oligo adds the cell barcode "
             "and UMI to the cDNA that is recovered for amplification."),
        protocol_graph_panels(graph, first_view=(("library", "recovered"),)),
        '<details><summary>Quality measurements in the later guide</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        '<details><summary>Oligo orders</summary><seq>', orders(), '</seq></details>',
        '</div>',
    ))


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
