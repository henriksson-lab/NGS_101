#!/usr/bin/env python3
"""Build the ACE-treated genomic DNA library view."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as S
from seqprimers import read_spec, read_spec_table
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations, sequencing_limitation

OUT = HERE.parent / "ace-seq.html"


def render() -> str:
    graph = S.protocol_graph()
    plan = graph.sequencing["submitted_ace_library"]
    return "\n".join([
        head(S.SPEC.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{S.SPEC.TITLE}</h1>', info(S.SPEC.SOURCE),
        '<p>ACE-seq distinguishes 5hmC through protection and deamination. '
        'The selected converted DNA enters the Swift library workflow.</p>',
        '<p class="caveat">The diagrams distinguish physical uracil from the '
        'amplified readout. The inferred Swift reference does not assign the '
        'study’s exact adapter, primer contacts or sample index.</p>',
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        '<h2>Sequencing readout</h2>',
        '<p>The study used a 150-cycle NextSeq 500 kit in single-end mode. '
        'The acquired Read 1 and index cycle counts remain open.</p>',
        sequencing_limitation(plan),
        '<details><summary>Read settings</summary>',
        read_spec_table(
            [read_spec("Read 1", plan.read_lengths.get("Read 1"), "ACE-treated genomic insert", "include")],
            "The reported single-end acquisition supplies Read 1. The kit cycle count leaves the run mask open."),
        '</details>',
        '<h2>Library preparation</h2>',
        protocol_graph_panels(graph),
        '<details><summary>Reference library arms and conversion-control primers</summary>',
        panel(duplex_rows(S.FINAL_LIBRARY, unpaired=tuple(
            part.name + "'" for part in S.FINAL_LIBRARY if part.is_role_token())),
              caption=S.SPEC.FINAL_CAPTION),
        '<p>These primers assay conversion controls and do not construct the library.</p>',
        '<seq>', *S.SPEC.oligos(), '</seq>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        f'<p><a href="{S.SPEC.NOTES}">Research notes</a></p>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
