#!/usr/bin/env python3
"""Build the standard-plate RamDA-seq chemistry page."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import ramda_seq as S
import seqprimers as sp
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations, sequencing_limitation

OUT = HERE.parent / "ramda-seq.html"


def render() -> str:
    graph = S.protocol_graph()
    plan = graph.sequencing["loaded_library"]
    return "\n".join([
        head(S.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{S.TITLE}</h1>', info(S.SOURCE),
        '<p>The standard plate protocol makes cDNA from single-cell total RNA, '
        'then sequences the indexed Nextera XT library on a NextSeq 500.</p>',
        f'<p class="caveat">{S.CAVEAT}</p>',
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table(S.READ_SPECS, S.READ_SPECS_NOTE),
        sequencing_limitation(plan),
        '<details><summary>Inferred Nextera XT Read 1 entry</summary>',
        sp.diagram(plan.library, plan.primers, caption="Inferred Read 1 entry into the retained RamDA cDNA"),
        '</details>',
        '<h2>Library preparation</h2>',
        protocol_graph_panels(graph, collapse_precursors=True),
        '<details><summary>Primer orders and additional molecular diagrams</summary>',
        '<seq>', *S.oligos(), '</seq>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        f'<p><a href="{S.NOTES}">Research notes</a></p>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
