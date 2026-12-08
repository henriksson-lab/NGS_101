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

OUT = HERE.parent / "bliss.html"


def retained_route(graph, library_rows):
    start = graph.materials["blunted"]
    workflow = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for endpoint, title, note in (
        ("tagged", "Mark the existing break with the A1 adapter",
         "The adapter places the UMI and sample barcode immediately next to the break."),
        ("sheared", "Fragment DNA after break labelling",
         "The marked fragment preserves the original break junction."),
        ("rna", "Copy the tagged DNA into RNA and retain the RNA",
         "T7 transcription copies the identifier region and break-adjacent sequence."),
        ("ra3_ligated_rna", "Add the second adapter to the RNA",
         "RA3 supplies the end used for copying the RNA."),
        ("cdna", "Copy the marked RNA into cDNA",
         "The copied DNA retains the UMI and the in-read sample barcode."),
    ):
        material = graph.materials[endpoint]
        workflow.react(title, material.state.rows(), name=material.label, note=note)
    workflow.react("Amplify the cDNA library", library_rows,
                   name=graph.materials["pcr_product"].label,
                   note="The in-read A1 barcode is distinct from the unresolved technical index.")
    return workflow_panel(workflow, cls="long")


def render_page():
    spec = chem.SPEC
    graph = spec.protocol_graph().require_publishable()
    library = graph.sequencing["retained_library"].library
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    library_rows = duplex_rows(library, label="library", unpaired=unpaired)
    return assemble_page(graph, [
        head(spec.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{spec.TITLE}</h1>',
        f'<p>Identify native DNA breaks and count distinct captured molecules using UMIs. {spec.SOURCE}</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Read 1 carries the eight-base UMI, then the eight-base in-read sample barcode, '
        'then genomic sequence beginning at the break. The endogenous KBM7 experiments '
        'include paired MiSeq runs and single-end HiSeq runs. This page uses classic A1 as '
        'a representative adapter. Its exact sample assignments, native read cycles, '
        'technical index and opposite-mate content remain open.</p>',
        read_spec_table(spec.READ_SPECS, spec.READ_SPECS_NOTE),
        panel(library_rows, cls="long",
              caption="Regional classic A1 library in the source-reported Read 1 order."),
        AnnotationSlot.SEQUENCING,
        '<p>The supplementary adapter table prints the same barcode for A3 and A6. '
        'The retained route here uses A1.</p>',
        '<h2>Retained molecular route</h2>',
        retained_route(graph, library_rows),
        '<details><summary>Full preparation and material outcomes</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Adapter orders, conditional primer contacts and source discrepancies</summary>',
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
