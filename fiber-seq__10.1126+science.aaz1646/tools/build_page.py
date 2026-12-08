#!/usr/bin/env python3
"""Build the native human Fiber-seq view."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import fiber_seq as S
import seqprimers as sp
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations, sequencing_limitation

OUT = HERE.parent / "fiber-seq.html"


def render() -> str:
    graph = S.protocol_graph()
    plan = graph.sequencing["library"]
    return "\n".join([
        head(S.TITLE), '<main class="wrap" data-protocol-complete="true">',
        '<h1>Fiber-seq — native chromatin marking</h1>', info(S.SOURCE),
        f'<p><a href="{S.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>PacBio Sequel II records sequence and polymerase kinetics from '
        'the same original DNA molecule. The kinetics report methylated '
        'adenines, so one mapped fiber carries both genomic position and '
        'the accessibility pattern.</p>',
        sp.read_spec_table(S.READ_SPECS),
        panel(graph.materials["library"].state.rows(), cls="long",
              caption="Original K562 DNA duplex and a separate inferred "
                      "SMRTbell primer-target interval. Native ligation "
                      "and closure remain unresolved."),
        sequencing_limitation(plan),
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From marked chromatin to a native sequencing library</h2>',
        '<p>Hia5 methylates accessible adenines in native chromatin. '
        'After extraction, mechanical shearing shortens the original DNA '
        'for PCR-free library preparation.</p>',
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("marked", "nuclei"), ("shear_out", "dna_for_shearing"),
            ("prepared_library", "shear_out"),
        )),
        '<details><summary>Library evidence and source variants</summary>',
        info(S.CAVEAT),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details></main>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
