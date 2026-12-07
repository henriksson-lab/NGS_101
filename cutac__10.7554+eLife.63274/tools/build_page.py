#!/usr/bin/env python3
"""Build the native genomic CUTAC workflow."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import cutac as S
import seqprimers as sp
from chemdraw import protocol_graph_panels
from nextera import READ1_PRIMER, READ2_PRIMER
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations, sequencing_limitation

OUT = HERE.parent / "cutac.html"


def render() -> str:
    graph = S.protocol_graph()
    plan = graph.sequencing["loaded_pool"]
    reference = "Conditional Nextera-compatible read windows on the inferred A/B library"
    primers = (
        sp.custom("Read 1", "Reference A-side sequencing primer", READ1_PRIMER, reference),
        sp.custom("Read 2", "Reference B-side sequencing primer", READ2_PRIMER, reference),
    )
    sites = [sp.locate(plan.library, primer) for primer in primers]
    if any(site is None for site in sites):
        raise ValueError("Both reference read contacts must land on the displayed library")
    return "\n".join([
        head(S.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{S.TITLE}</h1>', info(S.SOURCE),
        '<p>Tethered tagmentation captures accessible genomic DNA. The diagram '
        'follows a conditional A/B library with the source-permitted custom PCR primers.</p>',
        '<p class="caveat">The exact study index members and commercial adapter occupancy '
        'remain open. The detailed protocol excludes Nextera and NEBNext PCR primers.</p>',
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table(S.READ_SPECS),
        sequencing_limitation(plan),
        '<h2>Library preparation</h2>',
        protocol_graph_panels(graph),
        '<details><summary>Conditional paired-read sites and full oligo orders</summary>',
        '<p>INFERRED — the fixed A and B adapter arms can place both reads at genomic '
        'fragment ends on the selected example. The priming contacts are a compatibility '
        'check; the experiment’s loaded sequencing primer stocks remain open.</p>',
        sp.diagram(plan.library, primers),
        '<seq>', *S.oligos(), '</seq>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        f'<p><a href="{S.NOTES}">Research notes</a></p>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
