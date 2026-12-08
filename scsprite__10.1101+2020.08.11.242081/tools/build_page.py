#!/usr/bin/env python3
"""Build native scSPRITE library and sequencing views."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import scsprite as M
import seqprimers as sp
from chemdraw import MolecularState, Scene, Workflow, panel, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page, sequencing_limitation

OUT = HERE.parent / "scsprite.html"


def retained_route(graph, plan):
    states = graph.materials
    three_tag = Scene()
    three_tag.strand("cell barcode", plan.library.segments[:4],
                     label="Logical tag order on one DNA fragment before nuclear lysis")
    route = Workflow(MolecularState("Prepared genomic DNA ends in intact nuclei",
                                    tuple(states["washed_tailed_nuclei"].state.rows())),
                     track_graph=False)
    route.react("Attach the three nucleus tags", three_tag.rows(),
                name="Cell barcode retained on tagged DNA",
                note="Each nucleus stays intact through the DPM, Odd and Even rounds.")
    route.react("Release and immobilize the crosslinked complexes",
                states["immobilized_complexes"].state.rows(), name="Bead-associated spatial complex",
                note="Separate DNA fragments remain associated in a complex after nuclear lysis.")
    route.react("Extend the retained tags with Odd, Even and Y-even",
                states["six_tagged_complexes"].state.rows(), name="INFERRED — tagged local junctions",
                note="The extra three tags assign the bead-associated fragments to the same cluster. "
                     "Only local sequence windows are established.")
    route.react("Release, amplify and recover the six-tag library",
                states["library"].state.rows(), name="Regional library after crosslink reversal",
                note="Crosslink reversal releases individual tagged DNA fragments. "
                     "Amplification and gel selection recover the sequencing library.")
    return workflow_panel(route, cls="long")


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    order = Scene()
    order.strand("identifier order", plan.library.segments,
                 label="Logical tag order on one scSPRITE molecule")
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>',
        '<p>Map genomic fragments to their parent nucleus and to a crosslinked spatial complex '
        'within that nucleus.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Read 1 carries the DPM tag and genomic sequence. Read 2 carries '
        'the other five tags. The first three parts identify the nucleus. '
        'All six identify a spatial complex within that nucleus.</p>',
        sp.read_spec_table(M.READ_SPECS, M.SEQUENCING_INTRO),
        panel(order.rows(), cls="long", caption=M.FINAL_CAPTION),
        '<p>Each read pair reports one tagged fragment. After mapping, the analysis groups separate '
        'fragments that share all six tags. Their joint membership in a recovered complex supports '
        'proximity inference.</p>',
        '<p>The published Methods specify six tags. The pipeline image shows five and its '
        'experimental scope is unassigned. The diagram follows the Methods.</p>',
        '<h2>Retained molecular route</h2>',
        retained_route(graph, plan),
        '<details><summary>Full in-nucleus tagging, complex recovery and library preparation</summary>',
        WorkflowSection("Complete molecular preparation"), '</details>',
        '<details><summary>Source tag orders, local contacts and parser scope</summary>',
        info(M.SOURCE), info(M.CAVEAT), sequencing_limitation(plan),
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW, AnnotationSlot.SEQUENCING, '</details>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
