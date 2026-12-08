#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import oligo_rows
from chemdraw import MolecularState, Workflow, duplex_rows, panel, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page
from seqprimers import read_spec_table

OUT = HERE.parent / "smart-seq.html"


def retained_route(graph, library_rows):
    start = graph.materials["rna"]
    workflow = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for endpoint, title, note in (
        ("first", "Copy polyadenylated RNA from the anchored oligo(dT)",
         "The printed CDS primer contributes one amplification handle."),
        ("switched", "Template-switch at the opposite end",
         "The commercial follow-on reagent supports the displayed handle inference."),
        ("amplified", "Amplify the full-length cDNA",
         "The amplified duplex supplies the retained Nextera input."),
        ("tagged", "Tagment the amplified cDNA",
         "The original modified Epicentre branch supplies selected cDNA fragments. "
         "Native transferred adapter sequence remains open."),
    ):
        material = graph.materials[endpoint]
        workflow.react(title, material.state.rows(), name=material.label, note=note)
    workflow.react("Complete the sequencing library", library_rows,
                   name=graph.materials["indexed"].label,
                   note="The reference library PCR is shown at regional scope.")
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    plan = graph.sequencing["indexed"]
    unpaired = tuple(segment.name + "'" for segment in plan.library if segment.is_role_token())
    library_rows = duplex_rows(plan.library, label="library", unpaired=unpaired)
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Copy full-length human polyadenylated RNA and prepare the original '
        'tagmented library. <a href="https://doi.org/10.1038/nbt.2282">'
        'Ramsköld et al. (2012)</a>.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The selected human reference sample produced one 50-base cDNA read on Genome '
        'Analyzer IIx. Exact occupied primer and index acquisition remain open.</p>',
        read_spec_table(chem.READ_SPECS),
        panel(library_rows, cls="long", caption=chem.FINAL_CAPTION),
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        retained_route(graph, library_rows),
        '<details><summary>Full tagmented preparation and material outcomes</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Original cDNA oligo, commercial references and sample scope</summary>',
        f'<p>{chem.CAVEAT}</p>',
        f'<p>{plan.limitation}</p>',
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
