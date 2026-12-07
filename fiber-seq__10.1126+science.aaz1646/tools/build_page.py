#!/usr/bin/env python3
"""Build the native human Fiber-seq view."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import fiber_seq as S
import seqprimers as sp
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations, sequencing_limitation

OUT = HERE.parent / "fiber-seq.html"


def render() -> str:
    graph = S.protocol_graph()
    plan = graph.sequencing["library"]
    return "\n".join([
        head(S.TITLE), '<div class="wrap" data-protocol-complete="true">',
        '<h1>Fiber-seq — native chromatin marking</h1>', info(S.SOURCE),
        '<p>The selected human K562 workflow follows native genomic DNA '
        'through marking, recovery, shearing and PacBio sequencing.</p>',
        '<p class="caveat">The inferred hairpin window is a kit-family reference. '
        'Exact study adapter stocks, native junctions and primer placement remain open.</p>',
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table(S.READ_SPECS),
        sequencing_limitation(plan),
        '<h2>Library preparation</h2>',
        protocol_graph_panels(graph),
        f'<p><a href="{S.NOTES}">Research notes</a></p>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
