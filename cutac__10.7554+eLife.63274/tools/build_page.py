#!/usr/bin/env python3
"""Build the native genomic CUTAC workflow."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import cutac as S
import seqprimers as sp
from chemdraw import Scene, panel, protocol_graph_panels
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
    endpoint = Scene()
    endpoint.strand("P5 to P7", plan.library.segments,
                    label="representative strand of the inferred A/B library")
    return "\n".join([
        head(S.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{S.TITLE}</h1>', info(S.SOURCE),
        f'<p><a href="{S.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The HiSeq 2500 mates read opposite ends of each retained genomic '
        'fragment. CUTAC enriches accessible DNA near antibody-targeted '
        'nucleosomes, and the mapped fragment coordinates supply the '
        'accessibility signal.</p>',
        sp.read_spec_table(S.READ_SPECS),
        panel(endpoint.rows(), cls="long", caption=S.FINAL_CAPTION),
        sequencing_limitation(plan),
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From targeted nucleosomes to nearby accessible DNA</h2>',
        '<p>Antibodies tether the loaded Tn5 near the marked nucleosome. '
        'Low-salt tagmentation marks nearby accessible DNA. SDS releases '
        'the tagmented material, and neutralization allows gap filling and '
        'copying with the source-permitted custom PCR primers.</p>',
        '<p>The detailed protocol excludes Nextera and NEBNext PCR primers. '
        'The published article and detailed protocol give different eluents.</p>',
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("targeted_cells", "cells"), ("gapped_ab", "targeted_cells"),
            ("sds_released_dna", "washed_beads"), ("library", "released_dna"),
        )),
        '<details><summary>Conditional paired-read sites and full oligo orders</summary>',
        '<p>INFERRED — the fixed A and B adapter arms can place both reads at genomic '
        'fragment ends on the selected example. The priming contacts are a compatibility '
        'check; the experiment’s loaded sequencing primer stocks remain open.</p>',
        sp.diagram(plan.library, primers),
        '<seq>', *S.oligos(), '</seq>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details></main>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
