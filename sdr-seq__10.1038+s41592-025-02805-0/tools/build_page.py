#!/usr/bin/env python3
"""Build SDR-seq from retained mixed amplicons and show recommended runs."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import Scene, panel, protocol_graph_panels
from page import head, info
from protocol_views import assemble_page

OUT = HERE.parent / "sdr-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    readouts = []
    for endpoint, strand, label, content in (
        ("dna_library", "gDNAcopies", "DNA library", "Cell barcode and genomic amplicon"),
        ("rna_library", "rnacopies", "RNA library", "Cell barcode, RT sample barcode and eight-base UMI"),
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
        view = Scene()
        view.strand(strand, graph.materials[endpoint].state.strands[strand].segs,
                    label=f"INFERRED — {label} regional view")
        readouts.append(panel(view.rows(), cls="long",
                              caption="Read 1 starts at the cell-identifier side. "
                                      "Read 2 contributes target sequence. Exact native "
                                      "primer contacts and the full bead oligo remain open."))
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<p>The same cell barcode links targeted genomic DNA and RNA-derived '
        'amplicons from each cell. The RNA molecules also carry an RT sample '
        'barcode and a molecule identifier.</p>',
        '<section id="sequencing-readout"><h2>Sequencing readout</h2>', *readouts,
        '<p>This view uses source V2 library arms. The detailed v1 protocol’s RNA '
        'indexing table labels the reverse primer R2N. Its narrative and published '
        'Supplementary Table 2 assign R2 to the RNA branch, as drawn here.</p>',
        '</section>', '<h2>Retained molecular route</h2>',
        '<p>In situ RT adds a sample barcode and an eight-base UMI only to the RNA '
        'copy. Droplet PCR installs the shared bead-derived cell barcode on '
        'both target classes. The same recovered mixture supplies separate '
        'overhang-specific index PCRs for the DNA and RNA libraries.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("rt_out", "fixed_cells"),
                                          ("mixed_amplicons", "uv_out"),
                                          ("dna_indexed", "dna_aliquot"),
                                          ("rna_indexed", "rna_aliquot"))),
        '<details><summary>Preparation variants and source discrepancies</summary>',
        '<p>The V1 proof of concept used R2N in both branches. Supplementary Table 3 '
        'names V2 RT primers for POP, while Table 1 prints the V1 primers without '
        'the V2 spacer. The POP choice remains unresolved.</p>',
        '<p>The article and detailed protocol differ on the RT dNTP units and the '
        'Maxima H Minus catalogue number. The graph follows the detailed protocol’s '
        '500 µM per nucleotide and leaves the catalogue discrepancy open.</p>',
        '</details>',
        '<details><summary>Full oligo orders</summary><seq>',
        *oligo_rows(M.oligos()), '</seq></details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
