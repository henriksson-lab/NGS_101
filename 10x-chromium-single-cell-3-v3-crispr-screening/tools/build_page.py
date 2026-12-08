#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import tenx_crispr as C
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations

OUT = HERE.parent / "10x-3prime-v3-crispr-screening.html"


def render() -> str:
    graph = C.protocol_graph()
    plan = graph.sequencing["library"]
    return "\n".join((
        head("10x 3′ gRNA capture with Feature Barcoding"),
        '<main class="wrap" data-protocol-complete="true">',
        '<h1>10x 3′ Feature Barcode — direct gRNA capture</h1>',
        '<p class="research-notes"><a href="01_10x-3p-crispr-screening.html">Research notes</a></p>',
        info('Commercial protocol: <a href="https://teichlab.github.io/scg_lib_structs/data/10X-Genomics/CG000184_ChromiumSingleCellSingleCell3v3_FeatureBarcodingtechnology_CRISPR_RevA.pdf">10x Genomics CG000184 Rev A</a>. '
             'The final library shown is the CS1 Feature Barcode output.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Read 1 reports the 16-base cell barcode and the 12-base UMI. '
        'Read 2 crosses 30 template-switch-derived bases before it reads the '
        'guide spacer. The eight-base i7 identifies the sample. CG000184 Rev A '
        'recommends 28 Read 1 cycles, eight i7 cycles and 91 Read 2 cycles. '
        'No i5 read is acquired. '
        'The cell barcode links the guide-feature reads to the separate '
        'gene-expression library.</p>',
        panel(duplex_rows(plan.library, label="Feature Barcode library"), cls="long",
              caption="Final indexed CS1 Feature Barcode library. The guide spacer "
                      "stands for the one present in the sampled RNA."),
        '<p>The final index-PCR diagram in the guide omits the template-switch '
        'segment from its sequence line. The model retains the 30 bases because '
        'the primer positions preserve that interval.</p>',
        '<h2>From the recovered cDNA to the Feature Barcode library</h2>',
        '<p>Short guide-feature cDNA is recovered from the supernatant. '
        'The bead-bound gene-expression cDNA goes to its own library. '
        'The feature copy gains the Read 2 and sample-index arms before '
        'double-sided selection retains the final library.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, annotations=False, first_view=(
            ("selected", "feature_cdna_pcr_product"),
            ("library", "index_pcr_product"),
        )),
        '<details><summary>Read table and primer placement</summary>',
        sp.section(plan.library, plan.primers, required_roles=plan.acquired_roles,
                   read_lengths=plan.read_lengths,
                   intro=f"CG000184 Rev A lists a minimum Read 2 length of {C.READ2_MINIMUM} bases for this library."),
        '</details>',
        '<details><summary>Vendor source discrepancies</summary>',
        render_annotations(graph, AnnotationSlot.INTRO),
        '</details></main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
