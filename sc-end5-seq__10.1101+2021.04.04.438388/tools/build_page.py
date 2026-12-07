#!/usr/bin/env python3
"""Build the sc-end5-seq library workflow and paired-read declaration."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as S
import seqprimers as sp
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
        '<p><a href="#sequencing-readout">Sequencing readout</a> · '
        f'<a href="{S.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(tuple(
            sp.read_spec(role, 75, 'Paired cDNA mate; exact primer site and insert entry remain unassigned',
                         'include')
            for role in ("Read 1", "Read 2")
        ), 'Both preparations use paired 75-base reads on HiSeq 2500. '
           'The original primer sites and acquired index cycles remain unassigned.'),
        '<p>The preprint compares reads to the <code>' + S.TS_OLIGO_ANALYSIS_3PRIME +
        '</code> template-switch interval. The cDNA panels show a compatible copy. '
        'Its full bead-oligo order and exact junction remain unassigned.</p>',
        '<h2>Library preparation</h2>',
        '<p>The retained cDNAs came from separate oligo(dT) and random-hexamer RT reactions. '
        'The preceding template-switch reaction adds the copied 5′-end handle shown at the start. '
        'The full preparation shows that transition for both branches.</p>',
        protocol_graph_panels(graph, first_view=(
            ("dt_library", "dt_switched"), ("random_library", "random_switched"),
        )),
        '<details><summary>Printed primer orders and conditional kit contacts</summary>',
        '<seq>', *(f'<p>{oligo}</p>' for oligo in S.oligos()), '</seq>',
        '<p>The historical 10x reference supplies the 5′ GEX end preparation, '
        'and the later revision illustrates bead architecture. The checked '
        'primer contacts depend on copying the displayed handles.</p>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
