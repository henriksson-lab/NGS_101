#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import rapid_v14 as M
import seqprimers as sp
from chemdraw import MolecularState, Workflow, panel, strand_row, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page

OUT = HERE.parent / "rapid-sequencing-v14.html"


def retained_route(graph):
    states = graph.materials
    start = states["dna_for_tag"]
    route = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    route.react("Fragment genomic DNA and install transposase tags",
                states["tagged"].state.rows(), name="Tagged genomic DNA fragments",
                note="INFERRED tag bases: ONT Dorado RAD114 template; the 3′ 50 nt are the MuA transposon end.")
    route.react("Attach the motor-loaded Rapid Adapter",
                states["loaded_library"].state.rows(), name="Adapted genomic DNA",
                note="The printed Rapid Adapter strand and the tagged strand are drawn apart: ONT does not publish the attachment joint.")
    return workflow_panel(route, cls="long")


def render():
    graph = M.protocol_graph()
    plan = graph.sequencing["loaded_library"]
    role, = plan.acquired_roles
    return assemble_page(graph, [
        head(M.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{M.TITLE}</h1>',
        '<p>Prepare genomic DNA for single-strand MinION or GridION reads using the '
        'SQK-RAD114 Rapid Adapter.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.nanopore_read_content_table(plan.library, M.MOTOR_ADAPTER_NAME, role=role,
                                      handling=plan.read_uses[role]),
        panel(graph.materials["loaded_library"].state.rows(), cls="long", caption=M.FINAL_CAPTION),
        '<p>The motor feeds a tagged strand from the Rapid Adapter end through the pore. '
        'The attachment mixture can carry other tagmentation products into loading. '
        'Flow Cell Tether is supplied separately during priming.</p>',
        '<p>The displayed adapter strand comes from the separately dated '
        '<a href="https://nanoporetech.com/document/chemistry-technical-document#adapter-sequences">ONT technical document CHTD_500 v1 rev AV, July 2026</a>. '
        'INFERRED — the tag bases are the sequence ONT\'s Dorado (v0.7.0) looks for directly after the adapter in '
        'RAD114 reads. Its 3′ 50 bases are, base for base, the native MuA transposon end, whose 3′-CA joins the '
        'genomic DNA. ONT does not publish the motor protein, the adapter–tag attachment chemistry, which bases '
        'meet at that joint or the tag\'s complementary strand. The first genomic base read remains open.</p>',
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        retained_route(graph),
        '<details><summary>Full input quantification, adapter preparation and flow-cell loading</summary>',
        WorkflowSection("Complete molecular preparation"),
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '<details><summary>Vendor source revisions and published adapter strand</summary>',
        info(M.SOURCE),
        '<ul>' + ''.join(f'<li>{oligo}</li>' for oligo in M.oligos()) + '</ul>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p></main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
