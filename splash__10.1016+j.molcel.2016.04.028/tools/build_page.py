#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import oligo_rows
from chemdraw import MolecularState, Workflow, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, WorkflowSection, assemble_page

OUT = HERE.parent / "splash.html"


def retained_route(graph):
    start = graph.materials["selected"]
    workflow = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for endpoint, title, note in (
        ("five_phosphate", "Prepare ligatable ends on the selected RNA duplex",
         "The selected RNA enters the ligation with 5′ phosphate and 3′ hydroxyl termini."),
        ("chimera", "Join the paired RNA fragments",
         "Proximity ligation records the RNA partners in a single covalent junction."),
        ("reversed_chimera", "Reverse the psoralen crosslink",
         "The ligation junction stays in the chimera."),
        ("linked_rna", "Add the custom RNA 3′ linker",
         "The linker supplies the region recognized by the spacer-bearing RT primer."),
        ("library_cdna", "Copy the RNA chimera",
         "The cDNA records both joined RNA regions."),
        ("circular_cdna", "Close the recovered single-stranded cDNA",
         "The circular template retains the two spacers from the RT primer."),
    ):
        material = graph.materials[endpoint]
        workflow.react(title, material.state.rows(), name=material.label, note=note)
    amplified = graph.materials["library_library"]
    workflow.react("INFERRED — amplify and index the library", amplified.state.rows(),
                   name=amplified.label,
                   note="The universal primer copies across the circle closure. Its daughter "
                        "provides the indexed-primer site. The copied arc excludes both spacers.")
    retained = graph.materials["retained_library"]
    workflow.react("Recover the target band from the final gel", retained.state.rows(),
                   name=retained.label,
                   note="The selected duplex retains both PCR-derived ends for paired acquisition.")
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Select crosslinked endogenous RNA duplexes and identify the joined regions '
        'by sequencing. <a href="https://doi.org/10.1016/j.molcel.2016.04.028">'
        'Aw et al. (2016)</a>.</p>',
        '<p>The later author protocol prints conflicting photoreversal wavelengths. '
        'The selected route follows the defining 2016 Methods.</p>',
        '<h2>Retained molecular route</h2>',
        '<p>The open route begins from the affinity-selected RNA duplex. A final gel '
        'selection retains the sequencing library after PCR.</p>',
        retained_route(graph),
        SequencingReadout(
            "loaded_library",
            caption="Inferred NEB Set 1 library for captured GM12892 RNA duplexes",
            note="The inferred Read 1 site enters the chimera cDNA. Read 2 encounters the fixed "
                 "linker-derived interval first. After trimming and merging, split alignments "
                 "assign the joined RNA regions.",
        ).render(graph),
        AnnotationSlot.SEQUENCING,
        '<details><summary>Full 2016 preparation, gel selection and material outcomes</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Printed oligos, 2017 comparison and independent controls</summary>',
        f'<p>{chem.SOURCE}</p>',
        f'<p>{chem.CAVEAT}</p>',
        '<seq>',
        *oligo_rows(chem.oligos()),
        '</seq>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></div>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
