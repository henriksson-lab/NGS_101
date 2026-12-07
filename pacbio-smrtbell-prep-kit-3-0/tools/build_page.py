#!/usr/bin/env python3
"""Build the PacBio SMRTbell prep kit 3.0 schematic."""
from __future__ import annotations
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parents[1] / "lib"))

import smrtbell as S
import seqprimers as sp
from chemdraw import annotation_rows, panel, protocol_graph_panels, strand_row
from dumbbell import dumbbell_rows
from page import caveat, head, info

OUT = HERE.parent / "smrtbell-prep-kit-3-0.html"


def render() -> str:
    graph = S.protocol_graph()
    plan = graph.sequencing["revio_library"]
    circuit = plan.library
    return "\n".join((
        head("PacBio SMRTbell prep kit 3.0"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>PacBio SMRTbell prep kit 3.0</h1>',
        '<p class="research-notes"><a href="01_smrtbell-prep-kit-3-0.html">Research notes</a></p>',
        info('PacBio procedure <a href="https://www.pacb.com/wp-content/uploads/Procedure-checklist-Preparing-whole-genome-and-metagenome-libraries-using-SMRTbell-prep-kit-3.0.pdf">102-166-600 Rev09</a>. '
             'The example uses plate 96A bc2002 and follows the Revio SPRQ binding route.'),
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table((
            sp.ReadContent(role, "molecule- and movie-dependent",
                           "Polymerase passes over both strands of the closed insert",
                           plan.read_uses[role])
            for role in plan.acquired_roles),
            "Repeated passes provide the observations for a HiFi consensus. "
            "The closed library has one covalent path through both hairpins."),
        panel(dumbbell_rows(S.SMRTBELL), cls="long",
              caption="INFERRED — the closed topology retains both insert strands and both hairpin joints."),
        caveat(f'INFERRED — the complementary adapter dT is inferred from the dA-tailed insert '
               f'and the documented overhang design. The <a href="{S.INDEX_SOURCE}">PacBio index table</a> '
               f'identifies the plate 96A bc2002 core. Its position within the hairpin, the full adapter '
               f'strands and the primer landing remain unassigned.'),
        '<p>The selected binding workflow ends at the retained Revio library for the SMRT Link '
        'loading calculation. The post-binding Qubit measurement uses a separate aliquot.</p>',
        '<h2>How the library is made</h2>',
        protocol_graph_panels(graph, cls="long", annotations=True, collapse_precursors=True,
                              first_view=(("library", "tailed"),)),
        '<details><summary>One polymerase traversal</summary>',
        panel([strand_row(circuit), *annotation_rows(circuit)], cls="long",
              caption="One circuit in traversal order. The opposite insert strand and the "
                      "two hairpins belong to the same closed molecule."),
        '</details>', '</div>',
    ))


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__": main()
