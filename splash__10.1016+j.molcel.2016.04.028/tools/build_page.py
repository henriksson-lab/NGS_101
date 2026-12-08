#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import oligo_rows
from chemdraw import MolecularState, Workflow, duplex_rows, panel, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page
from seqprimers import read_spec_table

OUT = HERE.parent / "splash.html"


def retained_route(graph, library_rows):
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
    workflow.react("Amplify and index the library", library_rows,
                   name=graph.materials["library_library"].label,
                   note="The finished library is represented by regions. Exact copying "
                        "through the modified template and sample-index selection remain open.")
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    library = graph.sequencing["loaded_library"].library
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    library_rows = duplex_rows(library, label="library", unpaired=unpaired)
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Select crosslinked endogenous RNA duplexes and identify the joined regions '
        'by sequencing. <a href="https://doi.org/10.1016/j.molcel.2016.04.028">'
        'Aw et al. (2016)</a>.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Figure S2G reports 2×150-base paired reads from the NextSeq 500 library. '
        'The reads start at opposite ends of the chimera-derived cDNA. Split alignments '
        'after processing identify the joined RNA regions. Exact read entry and '
        'technical index acquisition remain open.</p>',
        read_spec_table(chem.READ_SPECS),
        panel(library_rows, cls="long", caption=chem.FINAL_CAPTION),
        AnnotationSlot.SEQUENCING,
        '<p>The later author protocol prints conflicting photoreversal wavelengths. '
        'The selected route follows the defining 2016 Methods.</p>',
        '<h2>Retained molecular route</h2>',
        '<p>The open route begins from the affinity-selected RNA duplex. A final gel '
        'selection retains the sequencing library after PCR.</p>',
        retained_route(graph, library_rows),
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
