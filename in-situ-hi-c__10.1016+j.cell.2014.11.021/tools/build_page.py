#!/usr/bin/env python3
"""Build the diagram-centric page for Rao et al. in situ Hi-C."""
from __future__ import annotations
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parents[1] / "lib"))

import insitu_hic as H
from chemdraw import (Scene, annotation_rows, junction_row, panel,
                      protocol_graph_panels, strand_row)
from page import head, info
from protocol_views import SequencingReadout, SourceRead

OUT = HERE.parent / "in-situ-hi-c.html"


def digest() -> str:
    return f'''<h2>Restriction digest inside intact nuclei</h2>
<h3>(1) MboI cuts the two strands on opposite sides of GATC</h3>
{panel(H.cleavage_scene().rows(), cls="small", caption="The cut coordinates belong to MboI: ^GATC on the top strand and CTAG^ on the bottom strand.")}
<h3>(2) The two products carry complementary 5′ GATC overhangs</h3>
{panel(H.cut_left_scene().rows(), cls="small", caption="Left-hand restriction fragment.")}
{panel(H.cut_right_scene().rows(), cls="small", caption="Right-hand restriction fragment.")}
'''


def fill_and_ligate() -> str:
    junction = H.contact_junction()
    rows = [*Scene.duplex(list(junction), label="contact product").rows(),
            junction_row(junction, "left filled suffix", "right filled prefix",
                         "proximity ligation"), *annotation_rows(junction)]
    return f'''<h2>Mark the ends, then proximity-ligate</h2>
<h3>(3) Klenow fills each recessed 3′ end</h3>
{panel(H.filled_left_scene().rows(), cls="small", caption="The left fragment receives GATC on its top strand; its A is biotin-14-dATP.")}
{panel(H.filled_right_scene().rows(), cls="small", caption="The right fragment receives CTAG on its bottom strand; its A is biotin-14-dATP.")}
<h3>(4) Blunt ends that are close in the nucleus ligate</h3>
{panel(rows, cls="small", caption="A contact between two filled MboI ends creates the derived GATCGATC junction. The two biotins lie on opposite strands; ** marks the exact ligation boundary.")}
'''


def library(graph) -> str:
    insert = graph.materials["selected"].state
    return f'''<h2>Enrich contact junctions and make the sequencing library</h2>
<h3>(5) Reverse crosslinks, shear, and capture biotin</h3>
{panel([strand_row(insert), *annotation_rows(insert)], cls="small", caption="After proteinase K/NaCl crosslink reversal and ethanol precipitation, DNA is sheared to 300–500 bp and double-sided AMPure XP size-selected (0.55×, then +30 µl) before MyOne Streptavidin T1 beads retain fragments carrying a biotin mark (Extended Experimental Procedures I.a.1 steps 18–41).")}
<h3>(6) On beads: repair ends, add dA, ligate an indexed Illumina adapter, and PCR</h3>
<p>End repair also removes biotin from unligated ends. Klenow exo minus adds dA and NEB Quick ligase attaches the indexed adapter. In the main route, 4–12 PCR cycles copy the bead-bound library before the T1 beads are separated and the supernatant undergoes two AMPure cleanups (steps 42–70). Step 60 gives an alternate pre-PCR heat release for bead lots that inhibit amplification.</p>
{panel(graph.steps["adapter_ligation"].geometry.rows(), cls="small", caption="INFERRED — standard TruSeq Y adapter with its 3′ dT, beside the source-defined 3′ dA insert ends.")}
{panel(graph.materials["ligated"].state.rows(), cls="small", caption="INFERRED — both strands after ligation; the distal TruSeq arms stay unpaired until PCR.")}
'''


def render() -> str:
    graph = H.protocol_graph()
    readout = SequencingReadout(
        "submitted_library",
        caption=("INFERRED — HIC003 contact library with standard TruSeq single-index arms around "
                 "the copied GATCGATC junction. The i7 bases and index width are unassigned."),
        reads=(
            SourceRead("Read 1", "Unassigned", "One genomic end of the contact fragment.", "include"),
            SourceRead("Read 2", "Unassigned", "The opposite genomic end of the same fragment.", "include"),
        ),
        after_html=("<p>The analysis aligns each mate independently. A junction-crossing pair passes the "
                    "chimeric-read assignment when one mate maps to both loci and the other maps to exactly one. "
                    "Later filters still apply.</p>"
                    "<p>Rao names only “an Illumina indexed adapter”. The TruSeq arms are drawn from "
                    "Illumina’s adapter sequence document as standard vendor chemistry. Nine short inserts "
                    "(24–66 bases) sampled from the GM12878 HIC003 archive show reciprocal TruSeq-compatible "
                    "read-through, with an eight-base word where the i7 index sits. These inserts lack the "
                    "GATCGATC motif, so they confirm the adapter class rather than a contact molecule. "
                    "Whether the index was acquired as a separate read is not reported.</p>"),
    )
    return "\n".join([head("in situ Hi-C library chemistry"), '<main class="wrap" data-protocol-complete="true">',
        '<h1>in situ Hi-C &mdash; MboI proximity ligation in intact nuclei</h1>',
        '<p><a href="01_in-situ-hi-c.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info(H.CITATION),
        '<h2>From in-nucleus ligation to the sequenced contact</h2>',
        '<p>This route follows the GM12878 HIC003 preparation. After fill-in '
        'and ligation, sheared contact DNA is size-selected '
        'for 300–500 bp fragments. The second size-selection supernatant carries '
        'degraded RNA and short DNA. Streptavidin retains biotin-marked DNA from '
        'the selected fraction. End repair, dA-tailing and ligation of an inferred TruSeq-type indexed adapter prepare the '
        'insert for PCR directly from the bead-bound library. The amplified supernatant '
        'is separated from the T1 beads before two AMPure selections. The library then '
        'leaves the second bead fraction in the transferred Tris eluate. The sample '
        'record gives a 400–600 bp range for the cleaned library, including adapters.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, annotations=True, first_view=(
            ("contacts", "nuclei"), ("decrosslinked", "contacts"),
            ("sheared", "purified_dna"), ("size_selection_beads", "sheared"),
            ("selected", "fragments"), ("repaired", "selected"),
            ("tailed", "post_end_repair_wash_retained"),
            ("ligated", "post_da_tail_wash_retained"), ("amplified", "washed_ligated"),
            ("pcr_supernatant", "amplified"), ("submitted_library", "pcr_supernatant"),
        )),
        readout.render(graph),
        '<details><summary>Supporting digests, junctions and library diagrams</summary>',
        digest(), fill_and_ligate(), library(graph), '</details></main>'])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__": main()
