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

OUT = HERE.parent / "paris.html"


def retained_route(graph, library_rows):
    start = graph.materials["selected"]
    workflow = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for endpoint, title, note in (
        ("chimera", "Join the selected RNA duplex partners",
         "RNA proximity ligation makes one covalent chimera."),
        ("reversed_chimera", "Reverse the psoralen crosslink",
         "The RNA ligation junction remains in the retained chimera."),
        ("tagged_rna", "Attach the inherited RNA adapter",
         "The selected HEK293/mES route attaches the adapter before copying."),
        ("library_cdna", "Copy the joined RNA",
         "The inherited spacer-bearing primer contributes sample barcode and duplicate tags."),
        ("cdna_circle", "Close the recovered single-stranded cDNA",
         "The gel-selected strand retains the two spacers on the native circle."),
    ):
        material = graph.materials[endpoint]
        workflow.react(title, material.state.rows(), name=material.label, note=note)
    workflow.react("Amplify the selected cDNA circle", library_rows,
                   name=graph.materials["library_library"].label,
                   note="INFERRED — P5-Solexa copies the circle away from both spacers; "
                        "P3-Solexa then anneals across the copied adapter core.")
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    library = graph.sequencing["loaded_library"].library
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    library_rows = duplex_rows(library, label="library", unpaired=unpaired)
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Capture paired regions of endogenous RNA and sequence the resulting chimeras. '
        '<a href="https://doi.org/10.1016/j.cell.2016.04.028">Lu et al. (2016)</a>.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The selected HEK293/mES adapter route yields a multiplexed NextSeq library. '
        'The sample barcode and duplicate tags guide preprocessing. Aligning the retained '
        'cDNA can identify the two joined RNA regions. The supplement does not print the '
        'NextSeq read lengths or index-read settings.</p>',
        read_spec_table(chem.READ_SPECS),
        panel(library_rows, cls="long", caption=chem.FINAL_CAPTION),
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        '<p>Gel selection enriches crosslinked duplexes before proximity ligation. '
        'The selected adapter route uses the procedure cited by the 2016 paper.</p>',
        retained_route(graph, library_rows),
        '<details><summary>Full 2016 adapter-route preparation and material outcomes</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Inherited adapter scope, separate HeLa route and later references</summary>',
        f'<p>{chem.SOURCE}</p>',
        f'<p>{chem.CAVEAT}</p>',
        f'<p>{chem.SEQUENCING_ENDING}</p>',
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
