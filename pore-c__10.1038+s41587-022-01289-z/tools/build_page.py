#!/usr/bin/env python3
"""Build the Pore-C nanopore readout and library workflow."""
from html import escape
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import pore_c as P
import seqprimers as sp
from chemdraw import panel, protocol_graph_panels
from nanopore_library import single_strand_rows
from page import head, info

OUT = HERE.parent / "pore-c.html"


def render() -> str:
    graph = P.protocol_graph()
    plan, = graph.sequencing.values()
    read = sp.ReadContent(plan.acquired_roles[0], "variable", "One strand of an intact multiway concatemer.",
                          sp.READ_USES["include"])
    return "\n".join([
        head("Pore-C library chemistry"), '<main class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true">',
        '<h1>Pore-C — intact multiway proximity concatemers</h1>',
        info('<a href="https://doi.org/10.1038/s41587-022-01289-z">Deshpande et al., Nature Biotechnology (2022)</a>.'),
        '<p><a href="01_pore-c.html">Research notes</a> · <a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From crosslinked chromatin to one nanopore concatemer</h2>',
        '<p>Permeabilization and SDS treatment make the crosslinked chromatin accessible. '
        'NlaIII digestion after the detergent quench leaves compatible 3′ overhangs. Proximity ligation joins '
        'the two pairs of facing ends in this three-fragment example. The two outside genomic '
        'flanks end at the drawing’s crop boundaries. The native terminal bases remain open. Reversing the '
        'crosslinks releases the joined DNA. SPRI selection enriches concatemers longer '
        'than 1.5 kb before SQK-LSK109 library preparation. Period MinION guides support '
        'the inferred adapter contact and show how the recovered DNA reaches sequencing.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("crosslinked_concatemer", "chromatin"),
            ("released_concatemer", "crosslinked_concatemer"),
            ("selected_concatemer", "precipitated_concatemer"),
            ("a_tailed_concatemer", "selected_concatemer"),
            ("amx_ligated", "cleaned_tailed_concatemer"),
            ("library", "amx_ligated"),
            ("loaded_library", "library"),
        )),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        panel(single_strand_rows(plan.library), cls="long",
              caption="INFERRED — one strand of a doubly AMX-adapted concatemer, from the inferred AATGT start of the 5′ AMX top strand to the inferred distal AMX arm, with two internal NlaIII contacts. Both edges are view boundaries; ONT does not publish the motor protein, leader or spacers 5′ of AATGT."),
        sp.read_spec_table((read,), plan.limitation),
        '<h3>Deposited reads and contact calling</h3>',
        '<p>The GM12878 deposit contains 13 NlaIII MinION runs. GEO reports Guppy 3.4.0rc3 '
        'in high-accuracy mode. Guppy can trim adapter signal before calling bases. The '
        'run-specific adapter trimming settings and the amount '
        'of adapter sequence retained in the deposited reads remain open. '
        f'<a href="{P.GM12878_SAMPLE}">GEO sample</a> · '
        f'<a href="{escape(P.GM12878_RUN_REPORT, quote=True)}">ENA run records</a> · '
        f'<a href="{P.GUPPY_GUIDE}">ONT Guppy documentation</a></p>',
        '<p>ONT’s later Dorado 2.1.0 guide gives front and rear adapter recognition sequences '
        'for SQK-LSK109. The examples describe searches near the two ends of a called read. '
        'The 22-base arm drawn at each end is the interval these two motifs share once the adjacent '
        'dT and insert dA are read as the ligation junction bases. The front motif adds the 5′ AATGT '
        'drawn before the left arm. Both are inferred recognition templates, not oligo orders. '
        'The original Pore-C libraries’ physical AMX boundaries and Guppy trimming remain unresolved. '
        f'<a href="{P.DORADO_LSK109_EXAMPLE}">Dorado adapter examples</a></p>',
        '<p>The historical author workflow starts from basecalled FASTQ and filters by '
        'length, keeping or rejecting whole reads. Split alignments then identify fragments '
        'on the same read. Adjacent alignments can span a ligation junction, and '
        'nonadjacent fragments can contribute an inferred contact pair. '
        f'<a href="{P.AUTHOR_READ_FILTER}">Pinned author filter</a></p>',
        '</section>',
        '<details><summary>LSK109 guide, occupancy and reference flank</summary>',
        '<p>The article and <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE149117">GSE149117</a> '
        'record SQK-LSK109. The <a href="' + P.LSK109_GUIDE + '">Rev AJ MinION guide</a> '
        'describes end preparation, AMX ligation and recovery. The study guide revision and '
        'sample-specific adapter occupancy remain unresolved. '
        'The period <a href="' + P.LSK109_REV_T_GUIDE + '">Rev T MinION guide</a> '
        'documents the separate Qubit aliquot and ligation input after optional end-preparation cleanup. '
        'ONT’s commercial AMX has a separate identity from the later AMX-F and Kit 14 '
        'adapters. The Rev AJ cleanup offers a long-fragment wash or a wash that '
        'retains all fragment sizes. The study leaves its post-ligation wash choice open. '
        '<a href="' + P.NLAIII_SOURCE + '">NEB documents the 3′ CATG overhang</a>. '
        'The MYC cut-end example uses the '
        '<a href="' + P.MYC_REFERENCE_URL + '">GRCh38 reference</a> for the region in Fig. 3c.</p>',
        '</details>',
        '</main>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
