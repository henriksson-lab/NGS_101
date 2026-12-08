#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import oligo_rows
from chemdraw import MolecularState, Scene, Workflow, panel, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_model import role
from protocol_views import WorkflowSection, assemble_page
from seqprimers import read_spec_table

OUT = HERE.parent / "yamat-seq.html"


def native_ligation_view(graph):
    reference_strand = graph.materials["sealed"].state.strands["ligated"]
    y5_dna, _, _, cca, y3, ddc = reference_strand.segs
    view = Scene()
    view.strand("ligated", (
        y5_dna, role("Y5 terminal RNA selected by discriminator"),
        role("native tRNA body and discriminator"), cca, y3, ddc,
    ), label="INFERRED — doubly ligated native mature tRNA region", mod3=reference_strand.mod3)
    view.junction("ligated", "Y5 terminal RNA selected by discriminator",
                  "native tRNA body and discriminator", "Y5 seal")
    view.junction("ligated", cca.name, y3.name, "Y3 seal")
    return view


def retained_route(graph, library_rows):
    start = graph.materials["recovered"]
    workflow = Workflow(MolecularState("Recovered deacylated native mature tRNA",
                                       tuple(start.state.rows())), track_graph=False)
    ligated = native_ligation_view(graph)
    workflow.react("Capture the mature tRNA with the matched Y adapter", ligated.rows(),
                   name="Covalently adapted mature tRNA",
                   note="The discriminator and mature CCA position the adapter so both tRNA ends can be sealed.")
    copied = graph.materials["first_strand"].state.strands["cdna"]
    first_strand = Scene()
    first_strand.strand("cDNA", copied.segs, label=copied.label)
    workflow.react("Copy the adapted tRNA", first_strand.rows(),
                   name="First-strand cDNA selected for amplification",
                   note="The TruSeq RTP priming and copied boundaries remain unresolved for the study kit. "
                        "The RNA template persists through copying.")
    workflow.react("Amplify, index and recover the mature-tRNA library", library_rows,
                   name="Native-PAGE selected sequencing library",
                   note="The selected gel region supplies the amplified library.")
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    rows = graph.materials["sequencing_handoff"].state.rows()
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Profile native mature tRNAs through their discriminator and CCA end. '
        '<a href="https://doi.org/10.1093/nar/gkx005">Shigematsu et al. (2017)</a>.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table(chem.READ_SPECS, chem.READ_SPECS_NOTE),
        panel(rows, cls="long", caption="Inferred regional structure of the recovered native library. "
              "The kit-end bases and the sample-index identity and width remain unresolved."),
        AnnotationSlot.SEQUENCING,
        '<p>The Y-3′ adapter’s terminal chemistry differs between the published Methods order '
        '(/3ddC/) and Results description (3′ OH). The drawing follows the Methods order.</p>',
        '<h2>Retained molecular route</h2>',
        retained_route(graph, rows),
        '<details><summary>Full tRNA preparation, adapter contacts and library workup</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Published oligos, contact example and kit evidence</summary>',
        f'<p>{chem.SOURCE}</p>',
        f'<p>{chem.CAVEAT}</p>',
        '<seq>',
        *oligo_rows(chem.oligos()),
        '</seq>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
