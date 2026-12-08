#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import eccdna_circle as chem
from chemdraw import MolecularState, Workflow, panel, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page
from seqprimers import read_spec_table

OUT = HERE.parent / "eccdna-circle-seq.html"


def retained_route(graph, library_rows):
    extracted = graph.materials["circle_enriched_fraction"]
    workflow = Workflow(MolecularState("Extracted mixture of circles and linear DNA",
                                       tuple(extracted.state.rows())), track_graph=False)
    cut = graph.materials["noti_treated"]
    workflow.react("Cut susceptible DNA in the circle-enriched mixture", cut.state.rows(),
                   name="Cut DNA and surviving circles",
                   note="The NotI drawing shows one susceptible chromosomal interval.")
    circles = graph.materials["native_circles"]
    workflow.react("Deplete free-ended DNA", circles.state.rows(),
                   name="Enriched pre-existing DNA circles",
                   note="This selection retains surviving circular DNA alongside possible residual material.")
    amplified = graph.materials["rca_product"]
    workflow.react("Amplify the retained circles", amplified.state.rows(),
                   name="Circle-derived rolling-circle products",
                   note="The original circular template gives repeated DNA copies before library fragmentation.")
    workflow.react("Fragment the copies and prepare the indexed library", library_rows,
                   name="Apollo 324 library boundary",
                   note="Sonicated circle-derived DNA enters the instrument. The adapter and six-base "
                        "barcode are known components whose positions remain open.")
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    rows = graph.materials["sequencing_library"].state.rows()
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Enrich and sequence pre-existing extrachromosomal DNA circles from yeast. '
        '<a href="https://doi.org/10.1073/pnas.1508825112">Møller et al. (2015)</a>.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Single-end HiSeq 2000 reads cover fragments from the amplified circles. '
        'The reported 141-base series and the 215-base S2, Z4 and R1 reads have distinct '
        'sample scopes. The six-base physical barcode supports demultiplexing.</p>',
        read_spec_table(chem.READ_SPECS),
        panel(rows, caption='Regional library component view. The sonicated insert, adapters and '
                            'six-base barcode are reported, while their molecular arrangement remains open.'),
        '<p>The reported depth differs between Methods (up to 100 Mb) and Results '
        '(40–100 million reads per population). Exact primer sites and index acquisition remain open.</p>',
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        retained_route(graph, rows),
        '<details><summary>Full circle recovery, depletion and library preparation</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Historical Apollo reference and source limits</summary>',
        f'<p>{chem.SOURCE}</p>',
        '<p>The Apollo program and library PCR conditions for this study remain unassigned. '
        'The separately documented PrepX program is a conditional reference.</p>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
