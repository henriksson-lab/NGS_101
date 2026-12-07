#!/usr/bin/env python3
"""Build GAGE-seq branch-specific library and readout views."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import gage_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page

OUT = HERE.parent / "gage-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    readouts = []
    references = []
    for heading, library, primers, caption, intro in M.FINAL_LIBRARIES:
        plan, = (plan for plan in graph.sequencing.values() if plan.library == library)
        readouts.extend((f'<h3>{heading}</h3>',
                         sp.read_spec_table(M.READ_SPECS[heading], M.READ_SPECS_NOTE)))
        unpaired = tuple(s.name + "'" for s in plan.library if s.is_role_token())
        references.extend((
            f'<h3>{heading}</h3>',
            panel(duplex_rows(plan.library, label="library", unpaired=unpaired),
                  cls="long", caption=caption),
            sp.section(plan.library, plan.primers, intro=intro, required_roles=plan.required_roles,
                       unassigned_roles=plan.unassigned_roles, show_read_content=False),
        ))
    caveat, corrections = M.CAVEAT.split("Model corrections in this pass", 1)
    corrections, unresolved = corrections.split("Open:", 1)
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        f'<div class="caveat">{caveat} {unresolved.strip()}</div>',
        '<h2>Sequencing readout</h2>', *readouts,
        '<h2>Library preparation</h2>', WorkflowSection('GAGE-seq library preparation'),
        '<details><summary>Source oligos and supporting molecular views</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        AnnotationSlot.AFTER_WORKFLOW, *references,
        info("Model corrections in this pass" + corrections), '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
