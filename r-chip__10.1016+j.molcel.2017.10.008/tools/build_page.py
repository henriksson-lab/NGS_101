#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import MolecularState, Workflow, duplex_rows, panel, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page

OUT = HERE.parent / "r-chip.html"


def retained_route(graph, library_rows):
    start = graph.materials["purified_hybrid_dna"]
    workflow = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for endpoint, title, note in (
        ("n9_copied_dna", "Copy the captured R-loop DNA strand",
         "The tailed random primer puts a handle at the copy’s 5′ end."),
        ("one_end_da_tailed", "Add one 3′ dA to the copied strand",
         "The other end carries the 5′ primer handle."),
        ("one_end_ligated_dna", "Ligate the adapter at the copied strand’s 3′ end",
         "One-ended ligation sets the direction from the adapter into the captured DNA."),
        ("production_opposite", "Copy from the barcoded PCR primer",
         "The selected inferred first copy introduces P5 and the flexible sample barcode."),
        ("production_duplex", "Copy from the opposite PCR primer",
         "The short primer binds the copied N9 handle and completes the representative duplex."),
    ):
        material = graph.materials[endpoint]
        workflow.react(title, material.state.rows(), name=material.label, note=note)
    workflow.react("Amplify the selected sequencing library", library_rows,
                   name=graph.materials["amplified_library"].label,
                   note="The reference gel range determines which library fragments are retained.")
    return workflow_panel(workflow, cls="long")


def render_page():
    spec = chem.SPEC
    graph = spec.protocol_graph().require_publishable()
    plan = graph.sequencing["sequencing_library"]
    unpaired = tuple(segment.name + "'" for segment in plan.library if segment.is_role_token())
    library_rows = duplex_rows(plan.library, label="library", unpaired=unpaired)
    return assemble_page(graph, [
        head(spec.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{spec.TITLE}</h1>',
        '<p>Map R-loop-associated genomic DNA with the strand-specific 2019 reference '
        'library from captured human chromatin.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        f'<p>{spec.SEQUENCING_INTRO}</p>',
        sp.read_spec_table(spec.READ_SPECS, sp.PARTIAL_GEOMETRY_NOTE),
        panel(library_rows, cls="long", caption=spec.FINAL_CAPTION),
        AnnotationSlot.SEQUENCING,
        '<p>The 2017 study and 2019 reference give different final gel ranges and PCR '
        'selection. This view follows the detailed 2019 reference.</p>',
        '<h2>Retained molecular route</h2>',
        retained_route(graph, library_rows),
        '<details><summary>Full capture, library workup and material outcomes</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Calculated sequencing-primer placement</summary>',
        sp.section(plan.library, plan.primers, heading="Sequencing primer",
                   required_roles=plan.acquired_roles, read_lengths=plan.read_lengths,
                   read_uses=plan.read_uses, show_read_content=False),
        '</details>',
        '<details><summary>Original study and 2019 reference evidence, discrepancies and oligo orders</summary>',
        f'<p>{spec.SOURCE}</p>',
        f'<p>{spec.CAVEAT}</p>',
        '<seq>',
        *oligo_rows(spec.oligos()),
        '</seq>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{spec.NOTES}">Research notes</a></p></div>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
