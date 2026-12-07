#!/usr/bin/env python3
"""Build the soluble-fragment CUT&RUN protocol page."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import cut_run as S
import seqprimers as sp
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations

OUT = HERE.parent / "cut-run.html"


def render() -> str:
    graph = S.protocol_graph()
    return "\n".join([
        head(S.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{S.TITLE}</h1>',
        '<p>Antibody-tethered MNase releases chromatin fragments. This workflow '
        'follows the soluble yeast DNA from recovery into library preparation.</p>',
        info(S.SOURCE),
        '<p class="caveat">The amplified strand shows intervals shared by the two '
        'cited Illumina preparation families. Exact 2017 adapter stocks, junctions and primer '
        'contacts remain unassigned.</p>',
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table(S.READ_SPECS[:2]),
        '<p>The source reports paired-end acquisition on HiSeq 2500. '
        'Loaded primer sites and index acquisition remain unassigned.</p>',
        '<h2>Library preparation</h2>',
        protocol_graph_panels(graph, collapse_precursors=True),
        '<details><summary>Extraction variants and acquisition comparisons</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        f'<p><a href="{S.NOTES}">Research notes</a></p>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
