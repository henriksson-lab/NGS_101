#!/usr/bin/env python3
"""Build the PacBio SMRTbell prep kit 3.0 schematic."""
from __future__ import annotations
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parents[1] / "lib"))

import smrtbell as S
import seqprimers as sp
from chemdraw import (MolecularState, Workflow, annotation_rows, duplex_rows,
                      panel, strand_row, workflow_panel)
from dumbbell import dumbbell_rows
from page import caveat, head, info
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page

OUT = HERE.parent / "smrtbell-prep-kit-3-0.html"


def retained_route(graph):
    states = graph.materials
    route = Workflow(MolecularState("Sheared genomic DNA", tuple(duplex_rows(states["dna"].state))),
                     track_graph=False)
    route.react("Repair fragment ends and add opposing 3′ dA tails",
                states["tailed"].state.rows(), name="Hairpin ligation substrate")
    route.react("INFERRED local contacts — close both ends with hairpin adapters",
                states["closed"].state, name="Closed SMRTbell",
                note="Each inferred dA/dT contact joins an end of the duplex to a hairpin. "
                     "Both strands of the insert now belong to one covalent path.")
    route.react("Recover closed molecules through nuclease treatment and size selection",
                states["library"].state, name="Retained closed SMRTbell library",
                note="The full route includes ligation cleanup, digestion of susceptible DNA, "
                     "and recovery of the retained size-selected molecules.")
    route.react("Anneal the sequencing primer and bind polymerase",
                states["revio_library"].state, name="Library retained for Revio loading",
                note="Binding cleanup removes excess polymerase. The retained library goes to "
                     "the SMRT Link loading calculation. Primer footprint and polymerase position are unassigned.")
    return workflow_panel(route, cls="long")


def render() -> str:
    graph = S.protocol_graph()
    plan = graph.sequencing["revio_library"]
    circuit = plan.library
    return assemble_page(graph, [
        head("PacBio SMRTbell prep kit 3.0"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>PacBio SMRTbell prep kit 3.0</h1>',
        '<p>Convert sheared genomic DNA into a closed template for repeated polymerase passes. '
        'The example follows the indexed Revio SPRQ route.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table((
            sp.ReadContent(role, "molecule- and movie-dependent",
                           "Polymerase passes over both strands of the closed insert",
                           plan.read_uses[role])
            for role in plan.acquired_roles),
            "Repeated passes provide the observations for a HiFi consensus. "
            "The closed library has one covalent path through both hairpins."),
        panel(dumbbell_rows(S.SMRTBELL), cls="long",
              caption="INFERRED — the closed topology retains both insert strands and both hairpin joints."),
        '<p>After entering through the primed adapter region, the polymerase traverses the insert '
        'in one orientation, passes a hairpin, and traverses the opposite strand in the reverse orientation. '
        'The adapter barcode is a sample identifier.</p>',
        caveat(f'INFERRED — the complementary adapter dT is inferred from the dA-tailed insert '
               f'and the documented overhang design. The <a href="{S.INDEX_SOURCE}">PacBio index table</a> '
               f'identifies the plate 96A bc2002 core. Its position within the hairpin, the full adapter '
               f'strands and the primer landing remain unassigned.'),
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        retained_route(graph),
        '<details><summary>Full genomic preparation, Revio binding and separate Qubit aliquot</summary>',
        WorkflowSection("Complete molecular preparation"),
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '<details><summary>One polymerase traversal</summary>',
        panel([strand_row(circuit), *annotation_rows(circuit)], cls="long",
              caption="One circuit in traversal order. The opposite insert strand and the "
                      "two hairpins belong to the same closed molecule."),
        '</details>',
        '<details><summary>Vendor procedure and source annotations</summary>',
        info('PacBio procedure <a href="https://www.pacb.com/wp-content/uploads/Procedure-checklist-Preparing-whole-genome-and-metagenome-libraries-using-SMRTbell-prep-kit-3.0.pdf">102-166-600 Rev09</a>. '
             'The example uses plate 96A bc2002 and follows the Revio SPRQ binding route.'),
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        '</details>',
        '<p class="research-notes"><a href="01_smrtbell-prep-kit-3-0.html">Research notes</a></p>',
        '</div>',
    ], collapse_detail_views=True)


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__": main()
