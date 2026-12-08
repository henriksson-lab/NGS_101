#!/usr/bin/env python3
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import nanopore_ligation as M
import seqprimers as sp
from chemdraw import MolecularState, Workflow, duplex_rows, panel, workflow_panel
from page import caveat, head, info
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page

OUT = HERE.parent / "nanopore-ligation-v14.html"


def retained_route(graph):
    states = graph.materials
    route = Workflow(MolecularState("Genomic DNA fragments", tuple(duplex_rows(states["dna"].state))),
                     track_graph=False)
    route.react("Repair fragment ends and add opposing 3′ dA tails",
                states["tailed_clean"].state.rows(), name="Recovered ligation substrate")
    route.react("Ligate the motor-associated adapter",
                states["library"].state.rows(), name="INFERRED — adapted duplex using the later DNA reference",
                note="The later disclosed adapter supports the local dA/dT contact. "
                     "Its complete motor-bearing assembly remains unassigned.")
    route.react("Recover and load the adapted DNA",
                states["loaded_library"].state.rows(), name="Loaded strand-reading library",
                note="The bead cleanup selects the adapted fraction. Its wash choice governs size "
                     "retention before a selected amount goes into the primed flow cell.")
    return workflow_panel(route, cls="long")


def render():
    graph = M.protocol_graph()
    plan = graph.sequencing["loaded_library"]
    role, = plan.acquired_roles
    return assemble_page(graph, [
        head(M.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{M.TITLE}</h1>',
        '<p>The SQK-LSK114 genomic DNA library is sequenced by passage of individual strands '
        'through a nanopore. This page follows the MinION and GridION preparation.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.nanopore_read_content_table(None, M.MOTOR_ADAPTER_NAME, role=role,
                                      handling=plan.read_uses[role]),
        panel(graph.materials["loaded_library"].state.rows(), cls="long",
              caption="INFERRED — adapted DNA duplex with the later disclosed local ligation contacts."),
        '<p>The motor at the adapter controls strand passage. Current changes are basecalled as '
        'a variable-length sequence. The exact entering strand and its first biological base '
        'remain unassigned. Flow Cell Tether is supplied separately during priming.</p>',
        caveat(M.CAVEAT),
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        retained_route(graph),
        '<details><summary>Full end preparation, ligation, quantification and flow-cell loading</summary>',
        WorkflowSection("Complete molecular preparation"),
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '<details><summary>Vendor source revisions, adapter orders and sequencing limits</summary>',
        info(M.SOURCE), info(M.MOTOR_LIMITATION),
        '<ul>' + ''.join(f'<li>{oligo}</li>' for oligo in M.oligos()) + '</ul>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p></main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
