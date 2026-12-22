#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from batch_page import oligo_rows
from chemdraw import Scene, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, handoff_section, render_annotations

OUT = HERE.parent / "sccc.html"


def render() -> str:
    graph = chem.protocol_graph()
    graph.require_publishable()
    expression = graph.materials["expression_library"].state
    expression_view = Scene()
    expression_view.strand("expression order", expression.segments,
                           label="Regional 10x expression library")
    return "\n".join((
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '<h2>From the barcoded cDNA to the retained junction library</h2>',
        '<p>The junction aliquot of the recovered droplet cDNA carries both the '
        'cell identifiers and the insertion flank. Enrichment PCR marks the '
        'amplicon for capture. Circularization brings the identifier and junction '
        'regions closer along the same molecule. Shearing and biotin capture '
        'retain junction-bearing fragments, and the custom adapter supplies '
        'the sample index before final PCR.</p>',
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        workflow_panel(workflow_from_protocol_graph(
            graph, "junction_library", stop_steps={"split_branches"},
            omit_unchanged={"junction_enrich_cleanup", "end_repair_bwb_wash",
                            "end_repair_rsb_wash", "junction_final_cleanup"},
        ), caption="Barcoded cDNA aliquot to scCC junction library"),
        '<details><summary>Complete molecular graph and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Separate gene-expression library and readout</summary>',
        info(graph.sequencing["expression_library"].limitation),
        panel(expression_view.rows(), cls="long",
              caption="Source-bounded expression endpoint. Its cell barcode allows "
                      "comparison with the junction readout."),
        '</details>',
        '<details><summary>Junction oligo orders, primer contacts and source evidence</summary>',
        '<seq>', *oligo_rows(chem.oligos()), '</seq>',
        info(chem.CAVEAT), info(chem.SEQUENCING_UNAVAILABLE), handoff_section(graph),
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        SequencingReadout(
            "junction_library",
            caption="INFERRED — productive fragment crossing the amplicon circle closure",
            note="Read 1 identifies the cell and transcript molecule. The same cell barcode "
                 "links each insertion to the separately sequenced expression library.",
            reads=chem.SOURCE_READS,
        ).render(graph),
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
