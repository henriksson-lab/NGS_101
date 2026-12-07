#!/usr/bin/env python3
"""Build the PacBio SMRTbell prep kit 3.0 schematic."""
from __future__ import annotations
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parents[1] / "lib"))

import smrtbell as S
import seqprimers as sp
from chemdraw import Row, annotation_rows, panel, protocol_graph_panels, strand_row
from dumbbell import dumbbell_rows
from page import caveat, head, info

OUT = HERE.parent / "smrtbell-prep-kit-3-0.html"


def render() -> str:
    cycle = S.polymerase_cycle()
    graph = S.protocol_graph()
    plan, = graph.sequencing.values()
    primer_rows = [
        Row(chunks=[("sequencing primer + polymerase  --->  [left hairpin primer site]", "r2", False)]),
        *dumbbell_rows(S.SMRTBELL),
        Row(chunks=[("                                      [right hairpin primer site]  <---  sequencing primer + polymerase", "r2", False)]),
    ]
    return "\n".join([head("PacBio SMRTbell prep kit 3.0"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>PacBio SMRTbell prep kit 3.0 &mdash; closed dumbbell libraries</h1>',
        '<p class="research-notes"><a href="01_smrtbell-prep-kit-3-0.html">Research notes</a></p>',
        info('Commercial protocol: PacBio WGS/metagenome procedure <a href="https://www.pacb.com/wp-content/uploads/Procedure-checklist-Preparing-whole-genome-and-metagenome-libraries-using-SMRTbell-prep-kit-3.0.pdf">102-166-600 Rev09</a>.'),
        caveat(f'The adapter terminal T drawn at the four junctions is inferred from the dA-tailed insert and PacBio&rsquo;s &ldquo;Overhang&rdquo; adapter design; procedure 102-166-600 Rev09 and training 102-390-900 Rev03 do not print it. The selected example uses plate 96A bc2002. The diagram retains the published index core and leaves its position within the complete hairpin unassigned. <a href="{S.INDEX_SOURCE}">PacBio&rsquo;s plate reference</a> identifies this core. Full hairpin arms and sequencing-primer bases remain unresolved.'),
        '<h2>Library preparation</h2>', protocol_graph_panels(graph, cls="long"),
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table([
            sp.ReadContent(role, str(plan.read_lengths.get(role, "not fixed")),
                           "Repeated passes over both insert strands", plan.read_uses[role])
            for role in plan.acquired_roles],
            "PacBio records repeated polymerase passes around a SMRTbell; cycle count is molecule- and movie-dependent."),
        '<details><summary>Library topology and polymerase path</summary>',
        '<h2>Prepare the insert and close both ends</h2>',
        '<h3>(1) Shear, repair damage and ends, and dA-tail</h3>',
        panel(S.end_prep_scene().rows(), cls="small", caption="The recommended WGS insert is 15–20 kb. Repair and A-tailing leaves one 3′ dA on both ends; 5′ phosphorylation is inferred from ligation competence, not stated by the procedure."),
        '<h3>(2) Ligate an overhang hairpin adapter to each end</h3>',
        panel(dumbbell_rows(S.SMRTBELL), cls="small", caption="INFERRED — the adapter's 3′ T is inferred from the dA-tailed insert and PacBio's “Overhang” adapter design; the inspected sources do not print it. The ds insert plus two hairpins is one covalently closed ssDNA path. ** marks the four sealed insert–adapter junctions. Adapter bases are proprietary, so the loops are structural labels rather than invented sequence. Optional SMRTbell adapter index plate 96A adapters replace the standard adapter in the ligation."),
        info('The ligation is purified with 1X (95 µL) SMRTbell cleanup beads before nuclease treatment.'),
        '<h3>(3) Nuclease removes every molecule that still has a free end</h3>',
        info('The 37 °C, 15 min nuclease treatment removes unligated DNA fragments and leftover SMRTbell adapter. A completely closed SMRTbell has no free 5′ or 3′ end and survives. A 3.1X (155 µL) cleanup with 35% v/v AMPure PB beads then removes the nucleases and progressively depletes fragments shorter than 5 kb (libraries &lt;10 kb use a 1X SMRTbell bead cleanup instead).'),
        '<h2>Sequencing-primer and polymerase binding</h2>',
        panel(primer_rows, cls="long", caption="Both identical hairpin adapters contain a standard sequencing-primer site. The current adapter and primer sequences are not published; both possible sites are shown without fabricated bases."),
        '<h3>One productive polymerase trajectory</h3>',
        panel([strand_row(cycle), *annotation_rows(cycle)], cls="long", caption="The polymerase reads insert strand 1, traverses the opposite hairpin, reads the reverse-complement strand, traverses the first hairpin, and continues for repeated passes. This order is generated from the dumbbell topology."),
        '</details>',
        '</div>'])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__": main()
