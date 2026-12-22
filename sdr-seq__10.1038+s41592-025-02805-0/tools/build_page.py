#!/usr/bin/env python3
"""Build SDR-seq from retained mixed amplicons and show recommended runs."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_views import SequencingReadout, assemble_page

OUT = HERE.parent / "sdr-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    readouts = []
    for endpoint, modality in (("dna_library", "dna"), ("rna_library", "rna")):
        label = f"{modality.upper()} library"
        readout = SequencingReadout(
            endpoint, caption=f"{label}, representative V2 S502/N701 product",
            label_segments=False,
        )
        readouts.extend((f'<h3>{label}</h3>', readout.render_library(graph)))
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<p>The same cell barcode links targeted genomic DNA and RNA-derived '
        'amplicons from each cell. The RNA molecules also carry an RT sample '
        'barcode and a molecule identifier.</p>',
        '<p><a href="#sequencing-readout">Sequencing readout</a></p>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2>Retained molecular route</h2>',
        '<p>In situ RT adds a sample barcode and an eight-base UMI only to the RNA '
        'copy. Droplet PCR installs the shared bead-derived cell barcode on '
        'both target classes. The same recovered mixture supplies separate '
        'overhang-specific index PCRs for the DNA and RNA libraries.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("rt_out", "fixed_cells"),
                                          ("mixed_amplicons", "uv_out"),
                                          ("dna_indexed", "dna_aliquot"),
                                          ("rna_indexed", "rna_aliquot"))),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<p>Read 1 starts on the cell-barcode side. Read 2 starts on the opposite side '
        'with a Nextera site for DNA or a TruSeq site for RNA. The outer P5 and P7 ends '
        'come from the published V2 indexing primers.</p>', *readouts,
        '<p>The detailed v1 protocol’s RNA indexing table labels the reverse primer R2N. '
        'Its narrative and published Supplementary Table 2 assign R2 to the RNA branch.</p>',
        '</section>',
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
