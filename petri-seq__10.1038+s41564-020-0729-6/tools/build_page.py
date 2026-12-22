#!/usr/bin/env python3
"""Build the diagram-centric PETRI-seq chemistry page."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import petri_seq as P
import seqprimers as sp
from chemdraw import oligo, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "petri-seq.html"


def oligos() -> str:
    rows = [
        oligo("Round-1 random-hexamer RT primer", P.round1_primer(), mods="/5Phos/"),
        oligo("Round-2 ligation oligo", P.round2_oligo(), mods="/5Phos/"),
        oligo("Round-2 linker", [P.seg("splint", P.LINKER_R2, placeholder=True)]),
        oligo("Round-3 ligation oligo", P.round3_oligo()),
        oligo("Round-3 linker", [P.seg("splint", P.LINKER_R3, placeholder=True)]),
    ]
    return "<seq>" + "".join(rows) + "</seq>"


def render() -> str:
    graph = P.protocol_graph()
    plan = graph.sequencing["library"]
    route = workflow_from_protocol_graph(
        graph, "library", stop_steps=frozenset({"round1_split"}),
        omit_unchanged=frozenset({
            "round1_pooling", "round2_split", "round2_pooling", "round3_split",
            "round3_pooling", "stop_tagmentation", "allocate_qpcr",
        }),
    )
    return assemble_page(graph, [
        head("PETRI-seq library chemistry"),
        '<div class="wrap" data-protocol-complete="true">',
        '<h1>PETRI-seq &mdash; split-pool indexing of cellular RNA</h1>',
        info('<a href="https://doi.org/10.1038/s41564-020-0729-6">Blattman et al. (2020)</a>. '
             'The walkthrough follows transcript-derived cDNA from laboratory <i>E. coli</i> MG1655.'),
        '<h2>Sequencing readout</h2>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              acquired_roles=plan.acquired_roles),
        sp.diagram(plan.library, plan.primers,
                   caption="INFERRED — representative Round-3-handle/Nextera library"),
        '<p>Read 1 carries the seven-base UMI and the three cell barcodes in reverse '
        'order of addition. Read 2 enters from the Nextera end and provides the '
        'transcript sequence used for alignment. The index reads identify the library.</p>',
        '<p class="caveat">The article reports the NextSeq cycle allocation. The '
        'diagram uses a kit-compatible primer arrangement and example index members. '
        'The PCR primers are the standard NEB i50x and Nextera N7xx sequences '
        '(inferred; the article names the kits without printing them), and the s7 '
        'complement they bind comes from the inferred Nextera gap-fill extension.</p>',
        '<h2>How the reads acquire their identifiers</h2>',
        '<p>Reverse transcription adds the first barcode. The cells are pooled and '
        'redistributed between rounds. Each linker aligns the next barcode oligo '
        'with the existing cDNA end. The '
        'third oligo adds the UMI and Read 1 handle. The selected duplex acquires '
        'the Read 2 arm during library finishing.</p>',
        workflow_panel(route, caption="One cDNA through the barcoding and library route"),
        '<details><summary>Full split-pool route and qPCR monitoring</summary>',
        protocol_graph_panels(graph),
        AnnotationSlot.INTRO,
        '</details>',
        '<details><summary>Barcoding oligos and compatible sequencing primer sites</summary>',
        oligos(),
        sp.section(plan.library, plan.primers, heading="Compatible sequencing primer sites",
                   required_roles=plan.acquired_roles, show_read_content=False),
        '<p><a href="01_petri-seq.html">Research notes</a></p>',
        '</details>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
