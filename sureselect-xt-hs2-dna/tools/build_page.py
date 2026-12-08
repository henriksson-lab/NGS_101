#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import sureselect as chem
from chemdraw import MolecularState, Workflow, duplex_rows, panel, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page
from seqprimers import read_content_table, section

OUT = HERE.parent / "sureselect-xt-hs2.html"


def retained_route(graph, library_rows):
    tailed = graph.materials["tailed"]
    workflow = Workflow(MolecularState("End-repaired genomic fragment with opposed 3′ dA ends",
                                       tuple(tailed.state.rows())), track_graph=False)
    ligated = graph.materials["ligated"]
    workflow.react("Attach the molecular-barcode adapters", ligated.state.rows(),
                   name="Inferred local adapter–genomic DNA junction",
                   note="The kit adaptor fits the 3′ dA end. The adapter-side dT is inferred, and "
                        "the relation of the paired end to the five read-start bases remains open.")
    workflow.react("Add the two sample indexes before capture", library_rows,
                   name="Representative indexed pre-capture library",
                   note="Each indexed library is cleaned, then pooled with other indexed libraries for capture.")
    hybrid = graph.materials["hybridized"]
    workflow.react("Select bait-bound genomic library fragments", hybrid.state.rows(),
                   name="Bait-bound selected library class",
                   note="The biotinylated bait supplies the contact used for streptavidin capture and washing.")
    workflow.react("Amplify and recover the enriched library", library_rows,
                   name="Indexed post-capture library",
                   note="Post-capture PCR copies the selected library. The sample-index and molecular-barcode "
                        "roles carry through to sequencing.")
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    plan = graph.sequencing["library"]
    rows = duplex_rows(plan.library, label="library")
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>The molecular-barcode branch prepares native genomic DNA for hybrid capture. '
        '<a href="https://www.agilent.com/cs/library/usermanuals/public/G9957-90000.pdf">Agilent guide G9957-90000 B0</a>.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Both genomic mates begin with five adapter-derived bases. One processing '
        'option takes the first three as the molecular barcode and discards the next two. '
        'The two eight-cycle index reads identify the sample. Genomic read lengths are user-selected.</p>',
        read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                           acquired_roles=plan.acquired_roles),
        panel(rows, cls="long", caption=chem.FINAL_CAPTION),
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        retained_route(graph, rows),
        '<details><summary>Full ligation, capture, washing and post-capture workup</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Agilent guide and compatible primer positions</summary>',
        f'<p>{chem.SOURCE}</p>',
        f'<p>{chem.CAVEAT}</p>',
        section(plan.library, plan.primers, intro=chem.SEQUENCING_INTRO, required_roles=plan.required_roles,
                read_lengths=plan.read_lengths, read_uses=plan.read_uses, show_read_content=False),
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
