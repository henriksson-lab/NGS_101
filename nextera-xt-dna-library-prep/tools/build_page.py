#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from chemdraw import MolecularState, Workflow, panel, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page
from seqprimers import unresolved_read_content_table

OUT = HERE.parent / "nextera-xt.html"


def retained_route(graph, library_rows):
    genomic = graph.materials["dna"]
    workflow = Workflow(MolecularState("Native genomic DNA",
                                       tuple(genomic.state.rows())), track_graph=False)
    tagged = graph.materials["neutralized"]
    workflow.react("Fragment genomic DNA and attach partial adapter ends", tagged.state.rows(),
                   name="Neutralized tagmentation products",
                   note="The native partial ends continue after neutralization. Their exact gaps remain open.")
    indexed = graph.materials["index_pcr_product"]
    workflow.react("Extend the retained products and add the XT-v2 indexes", indexed.state.rows(),
                   name="PCR daughter classes with representative index",
                   note="The reference N701 member illustrates one eight-base index. The "
                        "initial extension geometry and actual index pair remain open.")
    workflow.react("Recover the normalized sequencing library", library_rows,
                   name="Bead-normalized single-stranded library class",
                   note="After PCR cleanup and bead normalization, alkaline recovery releases "
                        "single strands. The retained polarity is unassigned.")
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    plan = graph.sequencing["library"]
    rows = graph.materials["library"].state.rows()
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>The standard Illumina workflow prepares genomic DNA with XT-v2 indexing '
        'and bead normalization.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The kit supports paired-end genomic reads. XT-v2 indexes are physically '
        'eight bases each. The guide describes the library boundary, while a run-specific '
        'primer position and acquisition schedule remain open.</p>',
        unresolved_read_content_table(None, plan.limitation, read_lengths=plan.read_lengths,
                                      acquired_roles=plan.acquired_roles, declared_only=True,
                                      read_uses=plan.read_uses, read_length_basis=plan.read_length_basis),
        panel(rows, cls="long", caption="Recovered single-stranded library class. "
              "The positions of the illustrated molecular regions and strand polarity remain open."),
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        retained_route(graph, rows),
        '<details><summary>Full tagmentation, cleanup, quality control and normalization</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Kit evidence and conditional index-primer contacts</summary>',
        f'<p>{chem.SOURCE}</p>',
        f'<p>{chem.CAVEAT}</p>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
