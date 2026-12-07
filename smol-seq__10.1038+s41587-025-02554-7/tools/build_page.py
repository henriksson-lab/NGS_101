#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
import seqprimers as sp
from chemdraw import (MolecularState, Workflow, duplex_rows, panel,
                      protocol_graph_panels, workflow_panel)
from page import head, info

OUT = HERE.parent / "smol-seq.html"


def render_page():
    graph = chem.protocol_graph()
    plan = graph.sequencing["rel_library"]
    start = graph.materials["bead_ssa"]
    released = graph.materials["released"]
    workflow = Workflow(MolecularState(start.label, start.state), track_graph=False)
    workflow.react("Release the barcode strand into the supernatant",
                   released.state.rows(), name=released.label)
    for action, material_id in (
        ("Build the partial-handle duplex in round 1", "rel_round1"),
        ("Add the complete adapters and indexes in round 2", "rel_round2"),
        ("Recover the size-selected library", "rel_library"),
    ):
        material = graph.materials[material_id]
        workflow.react(action, duplex_rows(material.state, label=material.label),
                       name=material.label)

    return "\n".join((
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        '<p><a href="01_smol_seq.html">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        info(chem.SEQUENCING_INTRO),
        panel(duplex_rows(plan.library, label="MQ barcode-1 library"), caption=chem.FINAL_CAPTION),
        sp.section(plan.library, plan.primers, required_roles=plan.acquired_roles,
                   read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                   unassigned_roles=plan.unassigned_roles),
        '<h2>How the released barcode reaches sequencing</h2>',
        '<p>The drawing follows one mefloquine barcode from the pooled assay. Ligand '
        'binding releases its reporter strand, drawn with six positions for the N5–7 region. '
        'The remaining bead-bound reporters supply a separate heat-recovered library.</p>',
        workflow_panel(workflow, caption="Representative released-reporter route"),
        '<details><summary>Full sensor preparation and both reporter libraries</summary>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True), '</details>',
        '<details><summary>Published oligo orders</summary>', *chem.oligos(), '</details>',
        '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
