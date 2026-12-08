#!/usr/bin/env python3
"""Build the readout and retained SMRTbell route for Express 2.0."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import smrtbell2 as M
import seqprimers as sp
from chemdraw import (annotation_rows, panel, protocol_graph_panels, strand_row,
                      workflow_from_protocol_graph, workflow_panel)
from page import head, info

OUT = HERE.parent / "smrtbell-express-2-0.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["sequencing_complex"]
    library = graph.materials["library"].state
    workflow = workflow_from_protocol_graph(
        graph, "annealed", stop_steps=frozenset({"repair_damage"}),
        omit_unchanged=frozenset({"wash_elute", "allocate_library_quant"}),
    )
    return "\n".join((
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        '<p>A polymerase follows one closed template through both strands of '
        'the genomic insert. The hairpins connect the opposite orientations. '
        'Circular consensus combines the insert passes into one sequence. '
        'This example uses unbarcoded adapters.</p>',
        panel(library.rows(), cls="long",
              caption="Closed SMRTbell with two hairpins. Adapter bodies and lengths are schematic."),
        sp.unresolved_read_content_table(
            plan.library, plan.limitation, acquired_roles=plan.acquired_roles,
            declared_only=True, read_uses=plan.read_uses),
        '<h2>From repaired DNA to a primed SMRTbell</h2>',
        workflow_panel(workflow, cls="long",
                       caption="Genomic duplex to primer-annealed template for Sequel diffusion loading"),
        '<p>The large-insert guide names Sequencing Primer v4 for diffusion loading. '
        'The local contact is inferred from PacBio’s primer drawing for a separate '
        'barcoded preparation. Its position within this unbarcoded hairpin remains open.</p>',
        '<details><summary>Full preparation, library fractions and loading</summary>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True),
        '</details>',
        '<details><summary>One polymerase traversal</summary>',
        panel([strand_row(plan.library), *annotation_rows(plan.library)], cls="long",
              caption="Traversal order through the two insert strands on one closed molecule."),
        '</details>',
        '<details><summary>Adapter-end evidence and Sequencing Primer v4</summary>',
        info(M.SOURCE), f'<p>{M.PRIMER_EVIDENCE} {M.SAMPLE_SETUP}</p>',
        '<seq>', *M.oligos(), '</seq>',
        '</details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
