#!/usr/bin/env python3
"""Build branch-qualified TEA-seq workflow and acquired readouts."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import tea_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page

OUT = HERE.parent / "tea-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    readouts = []
    references = []
    for heading, library, _, caption, intro in M.FINAL_LIBRARIES:
        plan, = (plan for plan in graph.sequencing.values() if plan.library == library)
        specs = M.READ_SPECS.get(heading)
        readout = sp.read_spec_table(specs, plan.limitation) if specs else (
            sp.read_content_table(library, plan.primers, plan.read_lengths, plan.read_uses,
                                  plan.acquired_roles) + info(plan.limitation))
        readouts.extend((f'<h3>{heading}</h3>', readout))
        unpaired = tuple(s.name + "'" for s in library if s.is_role_token())
        references.extend((
            f'<h3>{heading}</h3>',
            panel(duplex_rows(library, label="library", unpaired=unpaired),
                  cls="long", caption=caption),
            sp.section(library, plan.primers, intro=intro, required_roles=plan.required_roles,
                       show_read_content=False) if plan.primers else info(intro),
        ))
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        f'<div class="caveat">{M.CAVEAT}</div>',
        '<h2>Sequencing readout</h2>', *readouts,
        '<h2>Library preparation</h2>', WorkflowSection('TEA-seq library preparation'),
        '<details><summary>Full oligo orders and supporting molecular views</summary>',
        AnnotationSlot.AFTER_WORKFLOW, *references, '<seq>', *oligo_rows(M.oligos()),
        '</seq></details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
