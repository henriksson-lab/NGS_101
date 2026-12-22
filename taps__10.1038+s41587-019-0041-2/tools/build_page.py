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
         "The NEBNext index primer anneals across the published adapter site. The first copy places A opposite DHU."),
        ("taps_paired_copy", "Copy the opposite strand",
         "The second copy records T at the original modified cytosine position."),
    ):
        material = states[key]
        workflow.react(action, material.state.rows(), name=material.label, note=note)
    recovered = states["taps_library"]
    workflow.react("Amplify and recover the library", duplex_rows(recovered.state, label="Amplified library"),
                   name="Purified whole-genome TAPS copies",
                   note="The recovered copies carry the sequencing ends. The displayed outer ends are inferred.")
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
        '<p>Whole-genome TAPS of mouse embryonic stem-cell DNA reports 5mC '
        'and 5hmC together as T, after orienting each read to the original DNA '
        'strand. Unmodified C remains C in that orientation.</p>',
        sp.read_spec_table((
            sp.read_spec("Read 1", plan.read_lengths["Read 1"],
                         "Genomic insert, starting at its Read 1 end", plan.read_uses["Read 1"]),
            sp.read_spec("Read 2", plan.read_lengths["Read 2"],
                         "Opposite end of the same genomic insert, read in reverse orientation",
                         plan.read_uses["Read 2"]),
        ), "The accepted manuscript reports paired 80-base reads. The i7 position follows the NEB "
           "index primer (inferred); the study reports neither the index chosen nor an index read."),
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
        '<details><summary>Full whole-genome preparation, controls and loading</summary>',
        protocol_graph_panels(graph, collapse_precursors=True),
        '</details>',
        '<details><summary>Primer sites, indexed ends and run settings</summary>',
        info(M.SEQUENCING_INTRO),
        sp.section(library, plan.primers, required_roles=plan.acquired_roles,
                   read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                   unassigned_roles=plan.unassigned_roles, show_read_content=False),
        info(M.CAVEAT), AnnotationSlot.AFTER_WORKFLOW, HandoffSection(),
        '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
