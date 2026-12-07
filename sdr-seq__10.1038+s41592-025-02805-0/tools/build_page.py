#!/usr/bin/env python3
"""Build SDR-seq from retained mixed amplicons and show recommended runs."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_views import assemble_page

OUT = HERE.parent / "sdr-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    readouts = []
    for endpoint, label, content in (
        ("dna_library", "DNA library", "Cell barcode and genomic amplicon"),
        ("rna_library", "RNA library", "Cell barcode, RT sample barcode and eight-base UMI"),
    ):
        plan = graph.sequencing[endpoint]
        roles = {
            "Read 1": content, "Read 2": f"{label.split()[0]} amplicon",
            "Index 1 (i7)": "Library sample index", "Index 2 (i5)": "Library sample index",
        }
        readouts.extend((f'<h3>{label}</h3>', sp.read_spec_table(tuple(
            sp.read_spec(role, f'{plan.read_lengths[role]} recommended', roles[role], plan.read_uses[role])
            for role in plan.acquired_roles
        ), "Detailed protocol v1 recommendation. The exact executed run mask is unassigned.")))
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        f'<div class="caveat">{M.CAVEAT}</div>',
        '<h2>Sequencing readout</h2>', *readouts,
        '<h2>Library preparation</h2>',
        '<p>The first view starts at the bead-recovered mixed DNA/cDNA amplicons. '
        'In situ RT introduced the RT sample barcode and eight-base UMI on RNA-derived '
        'cDNA. Droplet PCR added the bead-derived cell barcode to both product classes. '
        'Each aliquot retains the mixture before its modality-preferential index PCR.</p>',
        protocol_graph_panels(graph, first_view=tuple((endpoint, "recover_amplicons_out")
                                                       for endpoint in graph.sequencing)),
        '<details><summary>Full oligo orders</summary><seq>',
        *oligo_rows(M.oligos()), '</seq></details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
