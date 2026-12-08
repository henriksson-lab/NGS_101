#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import smmip as chem
from chemdraw import MolecularState, Workflow, duplex_rows, panel, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page
from seqprimers import read_content_table, section

OUT = HERE.parent / "smmip.html"


def retained_route(graph, library_rows):
    hybrid = graph.materials["hybrid"]
    workflow = Workflow(MolecularState("Human DNA interval captured between probe arms",
                                       tuple(hybrid.state.rows())), track_graph=False)
    filled = graph.materials["filled"]
    workflow.react("Copy the genomic interval into the tagged probe", filled.state.rows(),
                   name="Gap-filled probe retaining its 12-base tag",
                   note="The copied DNA joins the tag-bearing molecular scaffold.")
    selected = graph.materials["selected"]
    workflow.react("Close the copied probe and retain the circular class", selected.state,
                   name="Exonuclease-resistant capture circle",
                   note="Ligation closes the copied gap. Digestion removes linear probe and genomic DNA.")
    workflow.react("Index and recover the amplified capture libraries", library_rows,
                   name="Conditional amplicon with the tag and sample index",
                   note="The production pool is adjusted using the separate MiSeq QC assay, then gel-selected. "
                        "Complete native PCR contacts on the circular template remain open.")
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    plan = graph.sequencing["library"]
    rows = duplex_rows(plan.library, label="library")
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Read captured native human genomic intervals with one tag per captured probe molecule. '
        '<a href="https://doi.org/10.1101/gr.147686.112">Hiatt et al. (2013)</a>.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The HiSeq 2000 run used two 101-base reads and one 8-base sample-index read. '
        'Read 2 begins with the 12-base molecular tag; Read 1 enters the genomic capture '
        'from the other side. The MiSeq runs used 152-base mates.</p>',
        read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                           acquired_roles=plan.acquired_roles),
        panel(rows, cls="long", caption=chem.FINAL_CAPTION),
        '<p>The 2013 Methods assign the common backbone and run oligos to Supplemental Table S9, '
        'which remains inaccessible. The shown handle and primer references come from the later '
        '2017 probe design.</p>',
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        retained_route(graph, rows),
        '<details><summary>Full probe capture, library recovery and MiSeq QC</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Later primer reference and original source discrepancies</summary>',
        f'<p>{chem.SOURCE}</p>',
        f'<p>{chem.CAVEAT}</p>',
        section(plan.library, plan.primers, intro=chem.SEQUENCING_INTRO,
                required_roles=plan.required_roles, read_lengths=plan.read_lengths,
                read_uses=plan.read_uses, show_read_content=False),
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
