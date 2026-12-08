#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import scribo_seq as chem
from chemdraw import MolecularState, Workflow, duplex_rows, panel, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page
from seqprimers import read_content_table, section

OUT = HERE.parent / "scribo-seq.html"


def retained_route(graph, library_rows):
    footprint = graph.materials["repaired_rpf"]
    workflow = Workflow(MolecularState("End-repaired ribosome footprint",
                                       tuple(footprint.state.rows())), track_graph=False)
    ligated = graph.materials["ligated_3p"]
    workflow.react("Attach the adapter at the footprint 3′ end", ligated.state.rows(),
                   name="3′-adapted footprint", note="The adapter supplies the reverse-transcription primer site.")
    copied = graph.materials["cdna"]
    workflow.react("Add the UMI at the opposite end and copy the footprint", copied.state.rows(),
                   name="Inferred first-strand footprint cDNA",
                   note="The 5′ RNA adapter places ten random bases before the footprint in the Read 1 direction.")
    workflow.react("Add plate and well indices and recover the footprint-sized library", library_rows,
                   name="Indexed, gel-selected footprint library",
                   note="The two PCR index primers identify the plate and the well separately.")
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    plan = graph.sequencing["library"]
    rows = duplex_rows(plan.library, label="library")
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Profile translated endogenous RNA from a single cell. '
        f'{chem.SOURCE}</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>NextSeq 500 Read 1 starts with the 10-base UMI and continues into the footprint. '
        'The separate i7 read identifies the plate, and i5 identifies the cell’s well.</p>',
        read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                           acquired_roles=plan.acquired_roles),
        panel(rows, cls="long", caption=chem.FINAL_CAPTION),
        '<p>The paper and released workflow describe opposite orders for the UMI and cell '
        'barcode in the processed record. The release writes the cell barcode first. These '
        'orders describe processing after the acquisition shown here.</p>',
        '<h2>Retained molecular route</h2>',
        '<p>The opening fragment is the RNA protected by a ribosome and recovered with '
        'ends compatible with adapter ligation.</p>',
        retained_route(graph, rows),
        '<details><summary>Full footprint preparation, plate pooling and gel recovery</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Inferred primer landing and barcode-processing evidence</summary>',
        f'<p>{chem.CAVEAT}</p>',
        section(plan.library, plan.primers, intro=chem.SEQUENCING_INTRO,
                required_roles=plan.required_roles, read_lengths=plan.read_lengths,
                read_uses=plan.read_uses, show_read_content=False),
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        AnnotationSlot.SEQUENCING,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
