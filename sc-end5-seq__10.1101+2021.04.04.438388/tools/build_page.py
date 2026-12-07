#!/usr/bin/env python3
"""Build the sc-end5-seq library workflow and paired-read declaration."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as S
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations

OUT = HERE.parent / "sc-end5-seq.html"


def render() -> str:
    graph = S.protocol_graph()
    return "\n".join([
        head(S.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{S.TITLE}</h1>', info(S.SOURCE),
        '<p>Droplet template switching preserves the transcript 5′ end. The oligo(dT) '
        'and random-hexamer preparations produce separate libraries.</p>',
        '<p class="caveat">The preprint’s ACATrGrGrG oligo belongs to the sc-end3-dT '
        'control. The full sc-end5 bead oligo, original kit revision and selected '
        'i7 well remain unresolved.</p>',
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        '<h2>Library preparation</h2>',
        protocol_graph_panels(graph),
        '<h2>Sequencing readout</h2>',
        '<p>Both preparations use paired 75-base reads on HiSeq 2500. '
        'The original primer sites and acquired index cycles remain unassigned.</p>',
        '<p>The preprint compares reads to the <code>' + S.TS_OLIGO_ANALYSIS_3PRIME +
        '</code> template-switch interval. The cDNA panels show a compatible copy. '
        'Its full bead-oligo order and exact junction remain unassigned.</p>',
        '<details><summary>Printed primer orders and conditional kit contacts</summary>',
        '<seq>', *(f'<p>{oligo}</p>' for oligo in S.oligos()), '</seq>',
        '<p>The historical 10x reference supplies the 5′ GEX end preparation, '
        'and the later revision illustrates bead architecture. The checked '
        'primer contacts depend on copying the displayed handles.</p>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        f'<p><a href="{S.NOTES}">Research notes</a></p>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
