#!/usr/bin/env python3
"""Build the native EM-seq v2 library schematic."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import emseq as M
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations, sequencing_limitation

OUT = HERE.parent / "nebnext-em-seq-v2.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["library"]
    library = plan.library
    unpaired = tuple(s.name + "'" for s in library if s.is_role_token())
    return "\n".join((
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        f'<p class="caveat">{M.CAVEAT}</p>',
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS),
        sequencing_limitation(plan),
        '<p>The LV UDI indexes are eight bases each. The selected well, exact index '
        'positions and instrument-specific i5 orientation are unassigned.</p>',
        '<h2>Library preparation</h2>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True),
        '<details><summary>Supporting molecular diagrams and trim motifs</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '<h2>Final sequencing library</h2>',
        panel(duplex_rows(library, label="library", unpaired=unpaired),
              cls="long", caption=M.FINAL_CAPTION),
        info(M.SEQUENCING_ENDING),
        "<p>Read 1 trim motif <code>" + M.TRIM_READ1 + "</code><br>"
        "Read 2 trim motif <code>" + M.TRIM_READ2 + "</code></p>",
        sp.unavailable_diagram(library, M.SEQUENCING_UNAVAILABLE),
        '</details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
