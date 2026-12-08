#!/usr/bin/env python3
"""Build the diagram-centric page for Rao et al. in situ Hi-C."""
from __future__ import annotations
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parents[1] / "lib"))

import insitu_hic as H
import seqprimers as sp
from chemdraw import (Scene, annotation_rows, duplex_rows, junction_row, panel,
                      protocol_graph_panels, strand_row)
from page import head, info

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
    insert, lib = graph.materials["selected"].state, graph.materials["amplified"].state
    return f'''<h2>Enrich contact junctions and make the sequencing library</h2>
<h3>(5) Reverse crosslinks, shear, and capture biotin</h3>
{panel([strand_row(insert), *annotation_rows(insert)], cls="small", caption="After proteinase K/NaCl crosslink reversal and ethanol precipitation, DNA is sheared to 300–500 bp and double-sided AMPure XP size-selected (0.55×, then +30 µl) before MyOne Streptavidin T1 beads retain fragments carrying a biotin mark (Extended Experimental Procedures I.a.1 steps 18–41).")}
<h3>(6) On beads: repair ends, add dA, ligate an indexed Illumina adapter, and PCR</h3>
<p>End repair (T4 PNK, T4 DNA polymerase, Klenow) also removes biotin from unligated ends; Klenow exo minus adds dA; NEB Quick ligase attaches the adapter; 4–12 PCR cycles off the beads are followed by AMPure XP 0.7× and a second 70 µl cleanup (steps 42–70).</p>
{panel(graph.steps["adapter_ligation"].geometry.rows(), cls="small", caption="INFERRED — compatible 3′ dT donor and source-defined 3′ dA insert ends.")}
{panel(graph.materials["ligated"].state.rows(), cls="small", caption="INFERRED — local ligated A/T junctions; exact adapter arms remain unassigned.")}
{panel([*Scene.duplex(list(lib), label="library").rows(), *annotation_rows(lib)], cls="small", caption="PCR-completed paired-end library. The protocol says only ‘Illumina indexed adapter’; it does not identify a kit generation, index count, or adapter bases.")}
'''


def read_table(graph) -> str:
    plan, = graph.sequencing.values()
    content = {"Read 1": "genomic locus on one side of the contact junction",
               "Read 2": "genomic locus on the other side of the contact junction"}
    return sp.read_spec_table([
        sp.read_spec(role, "101 bp for most data", content[role], plan.read_uses[role])
        for role in plan.acquired_roles],
        "Extended Experimental Procedures I.a.10 lists the sequencers and II.a.1 "
        "reports 101-base mates for most data. Native index cycles and "
        "sequencing-primer positions remain open.")


def render() -> str:
    graph = H.protocol_graph()
    final = graph.materials["submitted_library"].state
    unpaired = tuple(part.name + "'" for part in final if part.is_role_token())
    return "\n".join([head("in situ Hi-C library chemistry"), '<main class="wrap" data-protocol-complete="true">',
        '<h1>in situ Hi-C &mdash; MboI proximity ligation in intact nuclei</h1>',
        '<p class="research-notes"><a href="01_in-situ-hi-c.html">Research notes</a></p>',
        info('Defining source: <a href="https://doi.org/10.1016/j.cell.2014.11.021">Rao et al., <i>Cell</i> (2014)</a>.'),
        info('Crosslink chromatin, digest with MboI, fill the cohesive ends with biotin-dATP, and ligate while the nuclei remain intact.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Read 1 and Read 2 sequence opposite ends of a selected contact '
        'molecule. Most reported data use 101-base mates. The analysis maps each read '
        'independently, then associates the two loci to count a contact. '
        'A read can cross the ligation junction if its mate resolves the '
        'two-locus assignment. The source leaves the indexed adapter identity '
        'and index acquisition open.</p>',
        panel(duplex_rows(final, label="representative selected library", unpaired=unpaired),
              cls="long", caption="The two genomic arms flank the copied GATCGATC "
                                  "junction. Adapter domains remain unresolved."),
        info(H.LIBRARY_CAVEAT),
        '<h2>From in-nucleus ligation to the sequenced contact</h2>',
        '<p>After fill-in and ligation, sheared contact DNA is size-selected '
        'for 300–500 bp fragments. Streptavidin then retains biotin-marked '
        'DNA. End repair, dA-tailing and indexed adapter ligation prepare the '
        'insert for PCR. The retained library is recovered by two AMPure cleanups.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("contacts", "nuclei"), ("decrosslinked", "contacts"),
            ("sheared", "purified_dna"), ("size_selection_beads", "sheared"),
            ("selected", "fragments"), ("repaired", "selected"),
            ("tailed", "post_end_repair_wash_retained"),
            ("ligated", "post_da_tail_wash_retained"), ("amplified", "washed_ligated"),
            ("library", "pcr_supernatant"),
        )),
        '<details><summary>Read table and acquisition details</summary>',
        read_table(graph), '</details>',
        '<details><summary>Supporting digests, junctions and library diagrams</summary>',
        digest(), fill_and_ligate(), library(graph), '</details></main>'])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__": main()
