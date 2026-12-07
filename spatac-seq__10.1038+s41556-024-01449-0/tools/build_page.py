#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "spatac-seq.html"


def render() -> str:
    graph = chem.protocol_graph().require_publishable()
    terminal, plan = next(iter(graph.sequencing.items()))
    workflow = workflow_from_protocol_graph(
        graph, terminal, stop_steps={"quench_fixation"})
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<h2>Read layout</h2>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              read_uses=plan.read_uses, acquired_roles=plan.acquired_roles),
        info(chem.SEQUENCING_INTRO),
        info(chem.CAVEAT), AnnotationSlot.INTRO,
        '<h2>From fixed nuclei to one sequenced sublibrary</h2>',
        info(chem.SUMMARY),
        workflow_panel(workflow, cls="long"),
        '<details><summary>Full workflow, contributing wells and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True),
        '</details>',
        '<details><summary>Oligo orders and sequencing-primer placement</summary><seq>',
        *oligo_rows(chem.oligos()), '</seq>',
        sp.diagram(plan.library, plan.primers),
        '</details></main>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
