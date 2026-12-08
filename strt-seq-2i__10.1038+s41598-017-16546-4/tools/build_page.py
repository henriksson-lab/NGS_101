#!/usr/bin/env python3
"""Build the native STRT-seq-2i workflow and source-qualified readout."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SHARED = HERE.parents[1] / "strt-seq__10.1101+gr.110882.110" / "tools"
sys.path.insert(0, str(SHARED))

import strt
from page_parts import oligos
from chem import protocol_graph
from chemdraw import Workflow, duplex_rows, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page
import seqprimers as sp

OUT = HERE.parent / "strt-seq-2i.html"


def retained_library(graph):
    materials = graph.materials
    route = Workflow(workflow_from_protocol_graph(graph, "mrna").initial, track_graph=False)
    route.react("Copy the transcript 5′ end and the template-switch oligo",
                materials["template_switched_cdna"].state.rows(), name="Template-switched cDNA",
                note="Oligo(dT)-primed reverse transcription reaches the transcript end. "
                     "Template switching supplies the UMI and the handle for the first PCR.")
    route.react("Introduce the well index and amplify the cDNA",
                duplex_rows(materials["amplified_cdna"].state), name="Well-indexed cDNA",
                note="The well-index primer starts copying at the switched end. "
                     "P1A then amplifies the indexed templates in the same PCR.")
    route.react("Tagment and capture the biotinylated ends",
                duplex_rows(materials["captured_cdna"].state), name="Selected tagged 5′ fragment",
                note="The transposase supplies the subarray index. Streptavidin can also "
                     "retain other biotinylated fragments; the panel follows the TSO-ended class.")
    route.react("Recover the single-stranded template",
                materials["single_strand_template"].state.rows(), name="Heat-released cDNA strand",
                note="After adapter cleanup and washing, heat separates the selected strand "
                     "from its bead-retained partner.")
    route.react("Amplify the selected strand with P1 and P2",
                duplex_rows(materials["unselected_library"].state), name="Amplified two-index library",
                note="P1 makes the founding copy. P2 completes the other end during the same "
                     "PCR. The overlap with three subarray-barcode bases remains unresolved.")
    route.react("Recover the size-selected library",
                duplex_rows(materials["library"].state), name="Library after bead selection",
                note="The 0.5× supernatant continues to 1× bead capture and elution.")
    return workflow_panel(route)


def render() -> str:
    graph = protocol_graph().require_publishable()
    plan, = graph.sequencing.values()
    readout = sp.read_content_table(
        plan.library, plan.primers, plan.read_lengths, plan.read_uses,
        plan.acquired_roles, unplaced_reads=plan.unplaced_reads,
    )
    library = plan.library
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    return assemble_page(graph, (
        head("STRT-seq-2i library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>STRT-seq-2i — 5′-end single-cell RNA sequencing</h1>',
        info('<a href="https://doi.org/10.1038/s41598-017-16546-4">Published STRT-seq-2i Methods (2017)</a>.'),
        '<p class="research-notes"><a href="../strt-seq__10.1101+gr.110882.110/01_strt-seq.html#strt-seq-2i-conditions-from-the-methods-preprint-sci-rep">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        info("Read 1 starts with a six-base UMI and three G bases, followed by sequence from "
             "the transcript 5′ end. Index 1 identifies the subarray in eight bases. "
             "Index 2 identifies the source well in five bases. "
             "The occupied Read 1 primer site remains unresolved."),
        '<p>The published Methods report 45 acquired Read 1 bases. Supplementary '
        'Figure S1 describes 48 bases. This page uses the Methods run description.</p>',
        panel(duplex_rows(library, label="STRT-seq-2i library", unpaired=unpaired),
              caption="INFERRED — regional duplex showing the full-subarray-barcode outcome"),
        info("The duplex retains all eight subarray-barcode bases in the illustrated outcome. "
             "The PCR primer overlaps three of these bases; copying or proofreading at the site remains open."),
        '<h2>From the indexed cDNA 5′ end to a two-index library</h2>',
        retained_library(graph),
        '<details><summary>Read assignments, index handling and acquisition limits</summary>',
        readout, info(plan.limitation), '</details>',
        '<details><summary>Full indexed preparation, QC and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Second-PCR primer names and concentration discrepancy</summary>',
        AnnotationSlot.INTRO, '</details>',
        '<details><summary>Printed oligos and supporting index-primer sites</summary>',
        oligos(strt.TWO_I), AnnotationSlot.AFTER_WORKFLOW,
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   show_read_content=False, unplaced_reads=plan.unplaced_reads),
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
