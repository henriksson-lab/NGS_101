#!/usr/bin/env python3
"""Build original CAGE chemistry and the custom single-read layout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import cage as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page

OUT = HERE.parent / "cage.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    reads = sp.read_spec_table((
        sp.read_spec("Read 1", plan.read_lengths["Read 1"],
                     "Three-base sample barcode, EcoP15I site and 27-base transcript 5′ tag",
                     "extract_then_include"),
    ), "Selected HiSeq 2000 single-read run. Step 61 also offers a 36-cycle GAIIx run.")
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        f'<div class="caveat">{M.CAVEAT}</div>', AnnotationSlot.INTRO,
        '<h2>Sequencing readout</h2>', reads,
        '<p>The custom CAGE primer reads the transcript cap-proximal tag. '
        'TagDust removes linker artifacts before alignment and tag-start counting.</p>',
        '<h2>Library preparation</h2>', WorkflowSection('CAGE library preparation'),
        '<details><summary>Oligo orders, sequencing-primer placement and supporting diagrams</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        panel(duplex_rows(plan.library, label="library"), cls="long", caption=M.FINAL_CAPTION),
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   show_read_content=False, intro=plan.limitation),
        AnnotationSlot.AFTER_WORKFLOW, '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
