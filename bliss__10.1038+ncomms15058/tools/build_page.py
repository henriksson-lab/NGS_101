#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import oligo_rows
from chemdraw import MolecularState, Workflow, duplex_rows, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, WorkflowSection, assemble_page

OUT = HERE.parent / "bliss.html"


def retained_route(graph):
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
        ("rtp_annealed", "Pair RTP with the ligated RA3 end",
         "The 21-base contact leaves the RTP 5′ G outside the paired region."),
        ("cdna", "Copy the marked RNA into cDNA",
         "The copied DNA retains the UMI and the in-read sample barcode."),
    ):
        material = graph.materials[endpoint]
        workflow.react(title, material.state.rows(), name=material.label, note=note)
    first, opposite, library = chem.pcr_products(graph.materials["cdna"].state, *chem.pcr_primers())
    unpaired = tuple(part.name + "'" for part in library if part.is_role_token())
    library_rows = duplex_rows(library, label="Classic A1 library", unpaired=unpaired)
    workflow.react("Pair RP1 to the copied RA5 sequence", first.rows(),
                   name="RP1 on the first-strand cDNA")
    workflow.react("Copy the cDNA and add P5", opposite.rows(),
                   name="RPI on the complementary copy")
    workflow.react("Amplify both strands and add the indexed P7 end", library_rows,
                   name=graph.materials["pcr_product"].label)
    workflow.react("Recover the amplified library on AMPure beads", library_rows,
                   name=graph.materials["library"].label)
    return workflow_panel(workflow, cls="long")


def render_page():
    spec = chem.SPEC
    graph = spec.protocol_graph().require_publishable()
    return assemble_page(graph, [
        head(spec.TITLE),
        f'<div class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true"><h1>{spec.TITLE}</h1>',
        f'<p>Identify native DNA breaks and count captured molecules using UMIs. {spec.SOURCE}</p>',
        f'<p><a href="{spec.NOTES}">Research notes</a> · <a href="#sequencing-readout">Readout</a></p>',
        '<h2>Retained molecular route</h2>',
        retained_route(graph),
        SequencingReadout("retained_library",
            note="The classic A1 library uses the inferred TruSeq Small RNA oligo family. "
                 "The Read 1 footprint is derived from RA5. The six-base technical RPI index "
                 "is separate from the eight-base sample barcode inside Read 1.",
            caption="Inferred bead-purified classic A1 DNA with P5 and P7 ends",
            reads=(SourceRead("Read 1", "Run-specific",
                f"8-base UMI, 8-base A1 barcode {chem.A1_BARCODE}, then DNA starting at the native break.",
                "extract_then_include"),),
            after_html="<p>The endogenous KBM7 experiments include paired MiSeq runs and single-end HiSeq runs. "
                       "The example shows the shared Read 1 order. The sample-specific technical index, "
                       "cycle counts and opposite-mate content remain open.</p>"),
        AnnotationSlot.SEQUENCING,
        '<p>The supplementary adapter table prints the same barcode for A3 and A6. '
        'The retained route here uses A1.</p>',
        '<details><summary>Full preparation and material outcomes</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Adapter orders, conditional primer contacts and source discrepancies</summary>',
        '<seq>',
        *oligo_rows(spec.oligos()),
        '</seq>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '</div>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
