#!/usr/bin/env python3
"""Build the native STRT-seq-2i workflow and source-qualified readout."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SHARED = HERE.parents[1] / "strt-seq__10.1101+gr.110882.110" / "tools"
sys.path.insert(0, str(SHARED))

import strt
from page_parts import oligos, preamble
from chem import protocol_graph
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page
import seqprimers as sp

OUT = HERE.parent / "strt-seq-2i.html"


def render() -> str:
    graph = protocol_graph()
    plan, = graph.sequencing.values()
    readout = sp.read_content_table(
        plan.library, plan.primers, plan.read_lengths, plan.read_uses,
        plan.acquired_roles, unplaced_reads=plan.unplaced_reads,
    )
    intro = preamble(strt.TWO_I, complete=True).replace(
        '../strt-seq__10.1101+gr.110882.110/01_strt-seq.html',
        '../strt-seq__10.1101+gr.110882.110/01_strt-seq.html#strt-seq-2i-conditions-from-the-methods-preprint-sci-rep')
    return assemble_page(graph, (
        head("STRT-seq-2i library chemistry"), intro, AnnotationSlot.INTRO,
        '<h2>Sequencing readout</h2>', readout, info(plan.limitation),
        '<p>The published Methods report 45 acquired Read 1 bases. Supplementary '
        'Figure S1 describes 48 bases. This page uses the Methods run description.</p>',
        '<h2>Library preparation</h2>', WorkflowSection('STRT-seq-2i library preparation'),
        '<details><summary>Printed oligos and supporting index-primer sites</summary>',
        oligos(strt.TWO_I), AnnotationSlot.AFTER_WORKFLOW,
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   show_read_content=False, unplaced_reads=plan.unplaced_reads),
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
