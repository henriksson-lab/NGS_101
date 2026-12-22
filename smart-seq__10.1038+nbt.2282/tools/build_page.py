#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import oligo_rows
from chemdraw import MolecularState, Workflow, duplex_rows, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, WorkflowSection, assemble_page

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
         "The original Epicentre guide shows unlike transferred arms on staggered ends. "
         "The drawing leaves the stagger widths and native occupancy open."),
    ):
        material = graph.materials[endpoint]
        workflow.react(title, material.state.rows(), name=material.label, note=note)
    filled = graph.materials["initially_extended"].state
    workflow.react("Copy the transferred arms after retaining the tagged DNA",
                   duplex_rows(filled, unpaired=tuple(part.name + "'" for part in filled
                                                     if part.is_role_token())),
                   note="The guide places an initial extension before PCR denaturation.")
    workflow.react("Add cluster-generation ends in the nine-cycle PCR", library_rows,
                   name=graph.materials["indexed"].label,
                   note="The adaptor oligos introduce both outer tails. The diagram "
                        "uses the unbarcoded variant of Adaptor 2.")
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
        SequencingReadout(
            "indexed", caption=chem.FINAL_CAPTION,
            note="The selected human reference sample produced one 50-base cDNA read on Genome Analyzer IIx.",
            reads=(SourceRead("Read 1", 50, "Transcript-derived cDNA after the Epicentre arm", "include"),),
        ),
        AnnotationSlot.SEQUENCING,
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></div>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
