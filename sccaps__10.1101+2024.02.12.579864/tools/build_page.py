#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import sccaps_plus as chem
from chemdraw import MolecularState, Workflow, duplex_rows, panel, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page
from seqprimers import read_content_table, section

OUT = HERE.parent / "sccaps-plus.html"


def retained_route(graph, library_rows):
    initial = graph.materials["single_cell_dna"]
    workflow = Workflow(MolecularState("Genomic DNA from a single cell",
                                       tuple(initial.state)), track_graph=False)
    barcoded = graph.materials["gap_filled"]
    workflow.react("Place both cellular barcodes on the genomic fragment",
                   barcoded.state.rows(), name="Gap-filled cell-barcoded fragment",
                   note="The barcode pair is attached before DNA from the wells is pooled.")
    converted = graph.materials["reduced"]
    workflow.react("Convert 5hmC to DHU in the barcoded DNA",
                   converted.state.rows(), name="Barcoded fragment after selective conversion",
                   note="Oxidation proceeds through 5fC and 5caC. The subsequent reduction produces DHU.")
    workflow.react("Copy the conversion into an indexed sequencing library", library_rows,
                   name="Amplified, size-selected scCAPS+ duplex",
                   note="PCR copies the converted positions as T and adds the outer sample-index regions.")
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    plan = graph.sequencing["library"]
    rows = duplex_rows(plan.library, label="library")
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Profile 5-hydroxymethylcytosine in native single-cell genomic DNA. '
        '<a href="https://doi.org/10.1186/s13059-025-03708-1">Chen et al. (2025)</a>.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The two 120-base genomic reads start at opposite ends of the converted insert. '
        'A read T at a reference C position supports a 5hmC call; C and 5mC remain C in the '
        'selected conversion model. The two custom index reads recover the inner Tn5 cellular '
        'barcodes. Each physical barcode is eight bases, and the index cycle schedule is unassigned.</p>',
        read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                           acquired_roles=plan.acquired_roles),
        panel(rows, cls="long", caption=chem.FINAL_CAPTION),
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        retained_route(graph, rows),
        '<details><summary>Full cell preparation, conversion workup and library recovery</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Custom primer sites, demultiplexing and source evidence</summary>',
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
