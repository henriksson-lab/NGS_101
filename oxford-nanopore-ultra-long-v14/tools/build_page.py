#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import ultra_long as M
import seqprimers as sp
from chemdraw import MolecularState, Workflow, panel, strand_row, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page

OUT = HERE.parent / "ultra-long-v14.html"


def retained_route(graph):
    states = graph.materials
    start = states["input_dna_retained"]
    route = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    route.react("Sparsely fragment and tag genomic DNA",
                [strand_row(states["tagged"].state)], name="Tagged ultra-high-molecular-weight DNA")
    route.react("Attach the motor-loaded Rapid Adapter",
                states["adapted"].state.rows(), name="Adapted genomic DNA",
                note="The ONT-printed adapter strand is shown beside the tagged DNA; ONT does not publish the joining chemistry.")
    route.react("Recover and load the ultra-long library",
                states["loaded_library"].state.rows(), name="PromethION loading fraction",
                note="Precipitation and elution recover DNA before a separate portion is loaded. "
                     "The recovery does not select by adapter sequence.")
    return workflow_panel(route, cls="long")


def render():
    graph = M.protocol_graph()
    plan = graph.sequencing["loaded_library"]
    role, = plan.acquired_roles
    return assemble_page(graph, [
        head(M.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{M.TITLE}</h1>',
        '<p>Prepare ultra-high-molecular-weight genomic DNA for single-strand reads on PromethION.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.nanopore_read_content_table(plan.library, M.MOTOR_ADAPTER_NAME, role=role,
                                      handling=plan.read_uses[role]),
        panel(graph.materials["loaded_library"].state.rows(), cls="long", caption=M.FINAL_CAPTION),
        '<p>The motor feeds DNA from the Rapid Adapter end through the pore. '
        'The acquired length depends on the individual molecule.</p>',
        '<p>The displayed adapter strand comes from the separately dated '
        '<a href="https://oxfordnanoporedx.com/document/chemistry-technical-document">ONT technical document CHTD_500 v1 rev AV, July 2026</a>. '
        'INFERRED — the tag bases are the sequence ONT\'s Dorado (v0.7.0) looks for directly after the '
        'adapter in ULK114 reads; the 3′ 50 bases are the native MuA transposon end. ONT does not publish '
        'a second Rapid Adapter strand, the motor protein or the attachment chemistry, so the '
        'adapter–tag junction and first genomic base are not drawn.</p>',
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        retained_route(graph),
        '<details><summary>Full input handling, separate quantification, precipitation '
        'and PromethION loading</summary>',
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
