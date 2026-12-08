#!/usr/bin/env python3
"""Build the commercial GeoMx Seq Code NGS readout page."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as P
import seqprimers as sp
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations

OUT = HERE.parent / "geomx-dsp.html"


def render() -> str:
    graph = P.protocol_graph()
    plan = graph.sequencing["library"]
    return "\n".join((
        head(P.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{P.TITLE}</h1>', info(P.SOURCE),
        '<p>The sequencer counts synthetic tags released from a defined tissue '
        'area. The target identifier says what was measured, and the index pair '
        'says where the measurement came from.</p>',
        '<section id="sequencing-readout"><h2>Sequencing readout</h2>',
        info(P.SEQUENCING_INTRO),
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              plan.read_uses, plan.acquired_roles,
                              read_length_basis=plan.read_length_basis),
        sp.diagram(plan.library, plan.primers,
                   'Commercial Seq Code structure. The two mates cover the same '
                   '14-base UMI and 12-base target identifier in opposite directions. '
                   'The UMI supports deduplication. The illustrated canonical adapter '
                   'sequences are inferred; the regional lengths come from the manual.'),
        '</section>', '<h2>Retained molecular route</h2>',
        '<p>Patterned UV releases the tags from the selected area of illumination. '
        'The collected tags already carry a UMI and a target identifier. Amplification '
        'with the Seq Code pair for that collection well adds its spatial indexes and '
        'the outer flow-cell arms. Pooling preserves the well assignment through the index pair.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("tags", "bound"),
                                          ("amplified", "seqcode_aspirate"))),
        '<details><summary>Commercial and original study run differences</summary>',
        render_annotations(graph, AnnotationSlot.INTRO, collapse_detail_views=True),
        info(P.CAVEAT), handoff_section(graph), '</details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
