#!/usr/bin/env python3
"""Build the Pore-C nanopore readout and library workflow."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import pore_c as P
import seqprimers as sp
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_views import sequencing_limitation

OUT = HERE.parent / "pore-c.html"


def render() -> str:
    graph = P.protocol_graph()
    plan, = graph.sequencing.values()
    reads = tuple(
        sp.ReadContent(role, str(plan.read_lengths.get(role, "not fixed")),
                       "Intact multiway proximity concatemer",
                     plan.read_uses[role])
        for role in plan.acquired_roles
    )
    return "\n".join([
        head("Pore-C library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>Pore-C — intact multiway proximity concatemers</h1>',
        info('<a href="https://doi.org/10.1038/s41587-022-01289-z">Deshpande et al., Nature Biotechnology (2022)</a>.'),
        '<h2>Sequencing readout</h2>',
        '<p>A motor-bearing adapter feeds the intact concatemer into the pore without '
        'a sequencing primer. One read can span several restriction fragments. '
        'Their alignments are split computationally while retaining the read identity.</p>',
        sp.read_spec_table(reads, "Read length and the number of captured fragments depend on the molecule."),
        sequencing_limitation(plan),
        info('Kit scope differs across sources. The ONT Pore-C info sheet prints '
             'RPC_S1015_v1_revL_12Nov2019 but recommends SQK-LSK114. The article names '
             'SQK-LSK109, which supplies the reference for the inferred dA/dT adapter contact.'),
        '<h2>Library preparation</h2>',
        protocol_graph_panels(graph, annotations=True, collapse_precursors=True),
        '<details><summary>Source scope and research notes</summary>',
        '<p>The paper and <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE149117">GSE149117</a> '
        'report SPRI size selection for fragments greater than 1.5 kb. The extraction steps also '
        'use Oxford Nanopore’s later restriction-enzyme Pore-C procedure. The '
        '<a href="' + P.LSK109_GUIDE + '">matching LSK109 guide</a> describes end preparation, '
        'AMX ligation and recovery. Sample-specific adapter orientation, lot and occupancy remain open. '
        'The MYC cut-end example uses the '
        '<a href="' + P.MYC_REFERENCE_URL + '">GRCh38 reference</a> for the region in Fig. 3c.</p>',
        '<p><a href="01_pore-c.html">Research notes</a></p>',
        '</details>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
