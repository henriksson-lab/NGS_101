#!/usr/bin/env python3
"""Build the 10x Chromium 5′ Gene Expression v1 chemistry page."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import seqprimers as sp
import tenx_5p_v1 as V
from chemdraw import Segment, duplex_rows, oligo, panel, protocol_graph_panels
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
    content = (
        ("Read 1", "16-base cell barcode followed by the 10-base UMI", "extract"),
        ("Index 1 (i7)", "Sample index", "demultiplex"),
        ("Read 2", "Transcript-derived cDNA from the fragmented end", "include"),
    )
    return "\n".join((
        head("10x Chromium 5′ Gene Expression v1 chemistry"),
        '<div class="wrap" data-protocol-complete="true">',
        '<h1>10x Chromium Single Cell 5′ Gene Expression v1</h1>',
        '<p class="research-notes"><a href="01_10x-5p-ge.html">Research notes</a></p>',
        info('10x Genomics <a href="https://raw.githubusercontent.com/Teichlab/scg_lib_structs/master/data/10X-Genomics/CG000109_AssayConfiguration_VDJ_RevD.pdf">'
             'Technical Note CG000109 Rev D</a>, Table 2B and Figure 2.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table([
            sp.read_spec(role, plan.read_lengths[role], bases, handling)
            for role, bases, handling in content
        ], "Figure 2 gives the recommended single-index run. Read 1 ends at the UMI "
           "before the fixed template-switch sequence."),
        panel(duplex_rows(plan.library, label="5′ GEX library"), cls="long",
              caption="Read 1 starts at the bead-derived end. Read 2 starts at the opposite end and reads into the insert."),
        '<h2>How the transcript fragment acquires its identifiers</h2>',
        '<p>Template switching adds the cell barcode and UMI. After fragmentation, '
        'Read 2 adapter ligation and PCR retain the bead-derived end and add the i7 index.</p>',
        '<p>CG000109 prints two lengths for the same preamplification primer. '
        'The diagram follows the 20-base order in the 5′ Gene Expression table.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("switched", "first_strand"),
            ("amplified", "recovered"),
            ("tailed", "gex_cdna_input"),
            ("library", "tailed"),
        )),
        '<details><summary>Primer positions, source discrepancy and later guide measurements</summary>',
        PrimerBindingSection("library", "Final library", "Primer positions",
                             show_read_content=False).render(graph),
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '<p>Reaction and QC details from the later user guide remain unverified for the 2017 revision.</p>',
        '</details>',
        '<details><summary>Oligo orders</summary><seq>', orders(), '</seq></details>',
        '</div>',
    ))


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
