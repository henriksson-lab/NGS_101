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

OUT = HERE.parent / "ligr-seq.html"


def retained_route(graph):
    start = graph.materials["s1_recovered"]
    workflow = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for endpoint, title, note in (
        ("chimera", "Join the interacting RNA fragments",
         "Proximity ligation records the paired regions in one covalent RNA junction."),
        ("enriched", "Select RNA classes that survive RNase R treatment",
         "The retained class may contain crosslinked or circular molecules."),
        ("reversed_chimera", "Release the psoralen crosslink",
         "The ligation junction is retained after photoreversal."),
        ("first_strand", "Copy the joined RNA into cDNA",
         "The template contributes both RNA regions to the copied sequence."),
        ("ds_cdna", "Synthesize the second cDNA strand",
         "The universal primer anneals to the nucleotides added at the cDNA end. Clontech does not print its sequence."),
        ("amplified", "Amplify the cDNA and add the sequencing boundaries",
         "The historical SMARTer forward primer supplies the P5 side. The indexing primer "
         "contributes the P7-side interval supported by read-through."),
        ("page_library", "Recover the DNA selected by PAGE",
         "The selected DNA carries those PCR-derived ends into sequencing."),
    ):
        material = graph.materials[endpoint]
        workflow.react(title, material.state.rows(), name=material.label, note=note)
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Identify interacting regions of endogenous RNA in 293T cells. '
        '<a href="https://doi.org/10.1016/j.molcel.2016.04.030">Sharma et al. (2016)</a>.</p>',
        '<h2>Retained molecular route</h2>',
        '<p>The opening RNA has been crosslinked, trimmed and recovered. The retained '
        'route follows ligation, RNase R selection, crosslink reversal and cDNA preparation.</p>',
        retained_route(graph),
        '<p>The supplementary bead-cleanup wording leaves the retained SPRI fraction open. '
        'The final PAGE collection is stated separately.</p>',
        SequencingReadout("library", note=chem.SEQUENCING, caption=chem.FINAL_CAPTION,
                          reads=chem.READ_SPECS).render(graph),
        AnnotationSlot.SEQUENCING,
        '<details><summary>Full RNA preparation, library workup and material outcomes</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Historical kit, barcode limits and source wording</summary>',
        f'<p>{chem.SOURCE}</p>',
        f'<p>{chem.CAVEAT}</p>',
        '<seq>',
        *oligo_rows(chem.SPEC.oligos()),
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
