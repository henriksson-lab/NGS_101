#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import taps as M
import seqprimers as sp
from chemdraw import MolecularState, Workflow, duplex_rows, panel, protocol_graph_panels, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import HandoffSection, assemble_page

OUT = HERE.parent / "taps.html"


def retained_route(graph):
    states = graph.materials
    ready = states["da_tailed_dna"]
    workflow = Workflow(MolecularState(ready.label, tuple(ready.state.rows())), track_graph=False)
    for key, action, note in (
        ("ligated_library", "Ligate the forked adapters",
         "The printed adapter meets the dA-tailed fragment before conversion."),
        ("oxidation_2_product", "Oxidize modified bases in two rounds",
         "The whole-genome route recovers the adapted molecule between rounds."),
        ("converted_library", "Reduce 5caC to DHU",
         "DHU is a physical base in the converted input to PCR."),
        ("taps_first_copy", "Copy one converted strand",
         "The study's primer family supports the candidate first-copy geometry. The first copy has A opposite DHU."),
        ("taps_paired_copy", "Copy the opposite strand",
         "The second copy records T at the original modified cytosine position."),
    ):
        material = states[key]
        workflow.react(action, material.state.rows(), name=material.label, note=note)
    amplified = states["amplified"]
    workflow.react("Amplify the indexed duplex", duplex_rows(amplified.state, label="Amplified library"),
                   name=amplified.label, note="The displayed outer ends are candidate sites.")
    return workflow_panel(workflow, cls="long")


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    library = plan.library
    unpaired = tuple(s.name + "'" for s in library if s.is_role_token())
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Read 1 and Read 2 each traverse the end of the amplified genomic '
        'insert nearest their adapter in the 80-base paired run. In the original '
        'DNA strand’s orientation, 5mC and 5hmC both report T, and unmodified '
        'C reports C. The genomic i7 position is inferred. Its sequence and '
        'acquisition remain unassigned.</p>',
        panel(duplex_rows(library, label="whole-genome TAPS library", unpaired=unpaired),
              cls="long", caption=M.FINAL_CAPTION),
        AnnotationSlot.INTRO, AnnotationSlot.SEQUENCING,
        '<h2>From the adapted fragment to the TAPS readout</h2>',
        '<p>Ligation attaches the printed adapter before two oxidation rounds. '
        'Reduction converts 5caC to DHU. The PCR copies read through DHU to '
        'encode the modified positions as T. The low-input and cell-free '
        'libraries use one oxidation round.</p>',
        AnnotationSlot.BEFORE_WORKFLOW,
        retained_route(graph),
        '<details><summary>Mate assignments and acquisition settings</summary>',
        sp.read_content_table(library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles, unassigned_roles=plan.unassigned_roles,
                              read_length_basis=plan.read_length_basis),
        info(M.SEQUENCING_INTRO),
        '</details>',
        '<details><summary>Full whole-genome preparation, controls and loading</summary>',
        protocol_graph_panels(graph, collapse_precursors=True),
        '</details>',
        '<details><summary>Primer placement, candidate indexed ends and source scope</summary>',
        sp.section(library, plan.primers, required_roles=plan.acquired_roles,
                   read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                   unassigned_roles=plan.unassigned_roles, show_read_content=False),
        info(M.CAVEAT), AnnotationSlot.AFTER_WORKFLOW, HandoffSection(),
        '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
