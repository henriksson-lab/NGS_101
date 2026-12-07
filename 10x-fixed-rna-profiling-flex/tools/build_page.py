#!/usr/bin/env python3
"""Build Flex sequencing readouts and the retained sample workflow."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import flex as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "flex.html"


def render() -> str:
    graph = M.protocol_graph()
    ge, protein = graph.sequencing
    ge_flow = workflow_from_protocol_graph(graph, ge, stop_steps={"filter_sample"})
    antibody_flow = workflow_from_protocol_graph(graph, "protein_barcoded", stop_steps={"partition"})
    protein_flow = workflow_from_protocol_graph(graph, protein, stop_steps={"index_aliquots"})
    readouts = []
    references = []
    for heading, library, _, _, intro in M.FINAL_LIBRARIES:
        plan, = (plan for plan in graph.sequencing.values() if plan.library == library)
        readouts.extend((
            f'<h3>{heading}</h3>',
            sp.read_content_table(library, plan.primers, plan.read_lengths, plan.read_uses,
                                  plan.acquired_roles, read_length_basis=plan.read_length_basis),
            info(plan.limitation),
        ))
        references.append(sp.section(
            library, plan.primers, heading=heading, intro=intro, required_roles=plan.required_roles,
            show_read_content=False, read_length_basis=plan.read_length_basis))
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        f'<div class="caveat">{M.CAVEAT}</div>',
        '<h2>Sequencing readout</h2>', *readouts,
        '<h2>Library preparation</h2>',
        '<p>Start from the filtered suspension of fixed cells with hybridized probes and '
        'antibody tags. GEM reactions add cell barcodes and UMIs before the two reporter '
        'classes are recovered and preamplified together.</p>',
        '<h3>Antibody reporter in the GEM</h3>', workflow_panel(antibody_flow),
        '<h3>Probe reporter, shared preamplification and gene-expression finishing</h3>',
        workflow_panel(ge_flow),
        '<h3>Protein-expression finishing from its shared-pool aliquot</h3>',
        workflow_panel(protein_flow),
        '<details><summary>Full workflow, oligo orders and primer sites</summary>',
        protocol_graph_panels(graph, collapse_precursors=True),
        AnnotationSlot.AFTER_WORKFLOW,
        '<seq>', *oligo_rows(M.oligos()), '</seq>', *references, '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
