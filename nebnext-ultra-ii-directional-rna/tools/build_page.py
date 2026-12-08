#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import directional_rna as chem
import seqprimers as sp
from chemdraw import MolecularState, Workflow, duplex_rows, panel, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import PrimerBindingSection, WorkflowSection, assemble_page

OUT = HERE.parent / "nebnext-ultra-ii-directional-rna.html"


def retained_route(graph, library_rows):
    start = graph.materials["fragmented"]
    workflow = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for endpoint, title, note in (
        ("first", "Copy primed RNA into first-strand cDNA",
         "The first strand records the source RNA orientation."),
        ("second", "Synthesize the dUTP-marked second strand",
         "The complement carries uracil as the directional marker."),
        ("tailed", "Prepare the directional duplex ends",
         "The local reference shows the two opposed 3′ dA ends."),
        ("adapted", "Ligate the selected dT hairpin adapter",
         "The local cohesive contact is compatible with the cDNA end preparation."),
        ("ligation_cleanup_retained", "Recover the USER-treated library precursor",
         "The first-strand region is retained. The complete cleavage outcomes remain open."),
    ):
        material = graph.materials[endpoint]
        workflow.react(title, material.state.rows(), name=material.label, note=note)
    workflow.react("Amplify the E7335 indexed library", library_rows,
                   name=graph.materials["pcr_product"].label,
                   note="The selected vendor primer adds the sample-index interval.")
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    plan = graph.sequencing["library"]
    i7 = next(primer for primer in plan.primers if primer.role == "Index 1 (i7)")
    landing = sp.locate(plan.library, i7, n=len(chem.INDEX_1_IN_PRIMER))
    if landing is None:
        raise ValueError("The compatible i7 primer must land on the retained E7335 example")
    unpaired = tuple(segment.name + "'" for segment in plan.library if segment.is_role_token())
    library_rows = duplex_rows(plan.library, label="library", unpaired=unpaired)
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        f'<p>Prepare a directional library from purified mRNA or rRNA-depleted RNA. {chem.SOURCE}</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The compatible mate primers face opposite ends of the illustrated cDNA insert. '
        f'The compatible Index 1 starts at the copied i7 window <code>{landing.reads}</code>. '
        'The kit reference leaves actual sequencing primers, read acquisition and cycles open.</p>',
        sp.read_content_table(plan.library, plan.primers,
                              acquisition_unspecified=plan.acquisition_unspecified),
        panel(library_rows, cls="long", caption=chem.FINAL_CAPTION),
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        '<p>Second-strand dUTP marking and USER treatment support directional library '
        'selection. The displayed USER outcome and complete adapter processing remain inferred.</p>',
        retained_route(graph, library_rows),
        '<details><summary>Full Section 4 preparation and analytical aliquots</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Calculated primer placements and supporting molecular views</summary>',
        f'<p>{chem.CAVEAT}</p>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        PrimerBindingSection("library", "Compatible primer placement", "Sequencing primers",
                             show_read_content=False),
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></div>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
