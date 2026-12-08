#!/usr/bin/env python3
from pathlib import Path

from chem import S, protocol_graph
from chemdraw import Construct, MolecularState, Workflow, duplex_rows, panel, workflow_panel
from page import head
from page_parts import oligos
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page
import seqprimers as sp

OUT = Path(__file__).resolve().parents[1] / "strt-c1.html"


def material_rows(state):
    if isinstance(state, Construct):
        unpaired = tuple(segment.name + "'" for segment in state if segment.is_role_token())
        return duplex_rows(state, unpaired=unpaired)
    return state.rows()


def retained_route(graph):
    start = graph.materials["amplified_cdna"]
    workflow = Workflow(MolecularState(start.label, tuple(material_rows(start.state))), track_graph=False)
    for endpoint, title, note in (
        ("captured_ends", "Tagment and select biotin-bearing terminal fragments",
         "Tagmentation installs the chamber barcode. Affinity capture retains the terminal fragments."),
        ("digested_bound_mixture", "Digest the captured transcript-3′ fragments",
         "The selected transcript-5′ fragment retains the template-switch UMI."),
        ("released_strand", "Release and recover the single-stranded library",
         "The selected strand carries the transcript-5′ sequence and index handle."),
    ):
        material = graph.materials[endpoint]
        workflow.react(title, material_rows(material.state), name=material.label, note=note)
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = protocol_graph().require_publishable()
    (terminal, plan), = graph.sequencing.items()
    released = graph.materials[terminal].state
    return assemble_page(graph, [
        head("STRT-C1 library chemistry"),
        '<div class="wrap" data-protocol-complete="true">'
        '<h1>STRT-C1 — 5′-end single-cell RNA sequencing</h1>',
        '<p>Capture and sequence the 5′ ends of cellular transcripts. '
        '<a href="https://doi.org/10.1038/nmeth.2772">Islam et al. (2014)</a>.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>HiSeq 2000 Read 1 records the UMI, the template-switch junction and '
        'transcript sequence. The separate index read identifies the C1 chamber. '
        'The direct 187ss library consists of released single strands.</p>',
        sp.read_spec_table([
            sp.read_spec("Read 1", plan.read_lengths["Read 1"],
                         "5-nt UMI, GGG and transcript 5′ sequence", plan.read_uses["Read 1"]),
            sp.read_spec("Index 1 (i7)", plan.read_lengths["Index 1 (i7)"],
                         "Chamber-specific transposase index", plan.read_uses["Index 1 (i7)"]),
        ], "These settings apply to the direct 187ss acquisition. The comparison aliquot 187ds was amplified separately."),
        panel(released.rows(), caption="Released single-stranded library presented to HiSeq."),
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        '<p>The starting cDNA has the template-switch UMI and biotinylated ends. '
        'Selection retains the transcript-5′ fragment for direct sequencing.</p>',
        retained_route(graph),
        '<details><summary>Full C1 preparation, strand recovery and material outcomes</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Sequencing-primer positions, comparison aliquot and oligo orders</summary>',
        sp.diagram(plan.library, plan.primers,
                   caption="Reference orientation for the Read 1 and index primer positions."),
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        oligos(S.C1),
        '</details>',
        '<p class="research-notes"><a href="01_strt-c1.html">Research notes</a></p></div>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
