#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from chemdraw import MolecularState, Workflow, duplex_rows, panel, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page
from seqprimers import read_content_table, section

OUT = HERE.parent / "illumina-dna-prep.html"


def retained_route(graph, library_rows):
    bound = graph.materials["bound"]
    workflow = Workflow(MolecularState("Genomic DNA bound to bead-linked transposomes",
                                       tuple(bound.state.rows())), track_graph=False)
    washed = graph.materials["washed"]
    workflow.react("Fragment and tag genomic DNA on beads", washed.state.rows(),
                   name="Washed tagged fragments",
                   note="The retained bead-associated class carries the representative partial Nextera ends.")
    filled = graph.materials["gap_filled"]
    workflow.react("Extend the retained fragment ends", duplex_rows(filled.state, label="fragment"),
                   name="Inferred gap-filled S5/S7 fragment",
                   note="The first PCR hold supplies a compatible local reference. Native gap "
                        "completion and bead attachment are unresolved.")
    workflow.react("Add the unique dual indexes and recover the library", library_rows,
                   name="Representative size-selected genomic library",
                   note="The paired sample-index primers add flow-cell ends. Double-sided cleanup "
                        "retains the selected size class.")
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    plan = graph.sequencing["library"]
    rows = chem.final_rows()
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>The selected Illumina workflow prepares native genomic DNA with unique dual indexes.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The v12 guide recommends 151 cycles for each genomic mate and 10 cycles '
        'for each unique dual index. Both index reads identify the sample. '
        'The eight-base combinatorial-index kit has its own setup.</p>',
        read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                           acquired_roles=plan.acquired_roles, read_length_basis=plan.read_length_basis),
        panel(rows, cls="long", caption=chem.FINAL_CAPTION),
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        retained_route(graph, rows),
        '<details><summary>Full tagmentation, indexing and bead cleanup</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Guide, compatible read-primer sites and index variants</summary>',
        f'<p>{chem.SOURCE}</p>',
        '<p>The endpoint uses public Nextera arms and representative index windows. '
        'The composition of the native bead-linked transposome and its occupied geometry remain open.</p>',
        section(plan.library, plan.primers, intro=chem.SEQUENCING_INTRO, required_roles=plan.required_roles,
                read_lengths=plan.read_lengths, read_uses=plan.read_uses, show_read_content=False,
                read_length_basis=plan.read_length_basis),
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
