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
    route.react("Close both ends with indexed hairpin adapters",
                states["closed"].state, name="Closed SMRTbell",
                note="The 3′ dT pairs with the insert dA at each joint. Each cap retains the "
                     "paired bc2002 barcode and pad.")
    route.react("Recover closed molecules through nuclease treatment and size selection",
                states["library"].state, name="Retained closed SMRTbell library",
                note="The full route includes ligation cleanup, digestion of susceptible DNA, "
                     "and recovery of the retained size-selected molecules.")
    route.react("Anneal the sequencing primer and bind polymerase",
                states["library_for_plate"].state, name="Library prepared for Revio loading",
                note="Binding cleanup removes excess polymerase. A separate Qubit aliquot informs "
                     "the calculated dilution of the retained complex.")
    return workflow_panel(route, cls="long")


def render() -> str:
    graph = S.protocol_graph()
    plan = graph.sequencing["library_for_plate"]
    circuit = plan.library
    return assemble_page(graph, [
        head("PacBio SMRTbell prep kit 3.0"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>PacBio SMRTbell prep kit 3.0</h1>',
        '<p>Convert sheared human genomic DNA into a closed template for repeated polymerase '
        'passes with the plate 96A indexed Revio SPRQ route.</p>',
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
        '<details><summary>Vendor procedure and indexed adapter stem</summary>',
        panel(S.barcoded_terminal_view().rows(), cls="long",
              caption="Plate 96A terminal stem before ligation"),
        info('PacBio procedure <a href="https://www.pacb.com/wp-content/uploads/Procedure-checklist-Preparing-whole-genome-and-metagenome-libraries-using-SMRTbell-prep-kit-3.0.pdf">102-166-600 Rev09</a>. '
             'The example uses plate 96A bc2002 and follows the Revio SPRQ binding route.'),
        info(f'<a href="{S.TRAINING_SOURCE}">WGS training, p. 24</a> '
             f'<a href="{S.REVIO_SPRQ_SOURCE}">Revio SPRQ stock insert</a>'),
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        sp.read_spec_table((
            sp.ReadContent(role, "molecule- and movie-dependent",
                           "Polymerase passes over both strands of the closed insert",
                           plan.read_uses[role])
            for role in plan.acquired_roles),
            "Repeated passes provide the observations for a HiFi consensus. "
            "The closed library has one covalent path through both hairpins."),
        panel(S.closed_template_rows(), cls="long",
              caption="Closed bc2002 template with the source-supported junctions at both hairpins"),
        '<p>The polymerase enters through the primed adapter region and reads continuously '
        'around the closed molecule. Successive insert passes run in opposite orientations. '
        'The HiFi read is the consensus over the insert after the adapter regions are excluded. '
        'The adapter barcode identifies the sample.</p>',
        caveat(f'The reconstructed caps include the published 27-base loop, paired bc2002 barcode '
               f'and pad, and terminal 3′ dT. The Standard primer {S.STANDARD_PRIMER_STOCK} anneals '
               f'on the cap. Its ordered bases, occupied contact and first copied base remain open. '
               f'<a href="{S.PLATE_STRUCTURE_SOURCE}">PacBio plate structure, p. 14</a> '
               f'<a href="{S.INDEX_SOURCE}">PacBio index FASTA</a>.'),
        AnnotationSlot.SEQUENCING,
        '</section>',
        '<p class="research-notes"><a href="01_smrtbell-prep-kit-3-0.html">Research notes</a></p>',
        '</div>',
    ], collapse_detail_views=True)


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__": main()
