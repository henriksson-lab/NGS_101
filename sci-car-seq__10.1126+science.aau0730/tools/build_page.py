#!/usr/bin/env python3
"""Build the native retained-mixture sci-CAR branches and readouts."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import sci_car as M
import seqprimers as sp
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "sci-car-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    readouts = []
    references = []
    for heading, library, _, _, intro in M.FINAL_LIBRARIES:
        plan, = (plan for plan in graph.sequencing.values() if plan.library == library)
        readouts.extend((f'<h3>{heading}</h3>',
                         sp.read_spec_table(M.READ_SPECS[heading], M.READ_SPECS_NOTE)))
        references.append(sp.section(
            library, plan.primers, heading=heading, intro=intro, required_roles=plan.required_roles,
            show_read_content=False))
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        f'<div class="caveat">{M.CAVEAT}</div>',
        '<h2>Sequencing readout</h2>', *readouts,
        '<h2>Library preparation</h2>',
        '<p>Both branches start from retained bead-recovered cDNA and ATAC material. '
        'The separate aliquots preserve that mixed starting stock.</p>',
        protocol_graph_panels(graph, first_view=tuple((endpoint, "purified")
                                                       for endpoint in graph.sequencing)),
        '<details><summary>Supporting primer placement</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        *references, '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
