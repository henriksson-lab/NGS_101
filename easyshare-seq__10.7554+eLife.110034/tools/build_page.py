#!/usr/bin/env python3
"""Build easySHARE-seq native joint sequencing and branch workflows."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page

OUT = HERE.parent / "easyshare-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    readouts = []
    references = []
    for heading, library, _, caption, intro in M.FINAL_LIBRARIES:
        plan, = (plan for plan in graph.sequencing.values() if plan.library == library)
        roles = {
            "Read 1": "include", "Index 1 (i7)": "extract",
            "Index 2 (i5)": "demultiplex",
            "Read 2": "extract_then_include" if heading == "RNA library" else "include",
        }
        readouts.extend((
            f'<h3>{heading}</h3>',
            sp.read_content_table(library, plan.primers, plan.read_lengths, roles,
                                  plan.acquired_roles),
        ))
        references.extend((
            f'<h3>{heading}</h3>',
            panel(duplex_rows(library, label="library"), cls="long", caption=caption),
            sp.section(library, plan.primers, intro=intro, required_roles=plan.required_roles,
                       show_read_content=False),
        ))
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        AnnotationSlot.INTRO, f'<div class="caveat">{M.CAVEAT}</div>',
        '<h2>Sequencing readout</h2>',
        '<p>The reported NovaSeq 6000 S4 run acquires 150/17/8/150 cycles. Index 1 '
        'reads two cell-barcode blocks separated by TCT. Index 2 separates the modalities.</p>',
        *readouts,
        '<h2>Library preparation</h2>', WorkflowSection('easySHARE-seq library preparation'),
        '<details><summary>Full oligo orders and supporting molecular views</summary>',
        AnnotationSlot.AFTER_WORKFLOW, *references, '<seq>', *oligo_rows(M.oligos()),
        '</seq></details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
