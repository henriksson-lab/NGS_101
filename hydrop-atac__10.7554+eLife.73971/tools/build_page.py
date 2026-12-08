#!/usr/bin/env python3
"""Build the diagram-centric HyDrop-ATAC chemistry page."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import hydrop_atac as H
import seqprimers as sp
from chemdraw import annotation_rows, duplex_rows, oligo, panel, protocol_graph_panels, strand_row
from page import head, info

OUT = HERE.parent / "hydrop-atac.html"


def oligos() -> str:
    bead = H.bead_oligo()
    rows = [
        oligo("Final split-pool-barcoded bead oligo", list(bead),
              mods="/5Acryd//iThioMC6-D/"),
        oligo("HYi7 bulk-PCR primer", H.hyi7_primer(), mods="last two bonds are phosphorothioate"),
        oligo("HYi5 bulk-PCR primer", H.hyi5_primer()),
    ]
    return ("<h2>Bead oligo and PCR primers</h2>\n<seq>\n" + "\n".join(rows) + "\n</seq>\n"
            + panel([strand_row(bead), *annotation_rows(bead)], cls="small",
                    caption="Three 96-way split-pool extensions add barcode 1, barcode 2 and barcode 3. The completed 117-nt oligo ends in the s7 capture sequence."))


def sequencing(plan) -> str:
    lib = plan.library
    return sp.section(lib, plan.primers, heading="Sequencing primers", show_read_content=False,
        required_roles=plan.required_roles, read_lengths=plan.read_lengths,
        read_uses=plan.read_uses, unplaced_reads=plan.unplaced_reads,
        acquisition_unspecified=plan.acquisition_unspecified,
        unassigned_roles=plan.unassigned_roles, read_length_basis=plan.read_length_basis)


def render() -> str:
    graph = H.protocol_graph()
    plan = graph.sequencing["submitted_library"]
    return "\n".join([
        head("HyDrop-ATAC library chemistry"), '<main class="wrap" data-protocol-complete="true">',
        '<h1>HyDrop-ATAC &mdash; droplet single-cell chromatin accessibility</h1>',
        info('Defining source: <a href="https://doi.org/10.7554/eLife.73971">De Rop et al., <i>eLife</i> (2022)</a>.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The 50-base mates read opposite ends of accessible genomic DNA. '
        'The 52-cycle i7 read starts at the bead-derived end and covers '
        'three cell-barcode blocks and their intervening linkers. In the '
        'primer model it continues two bases into the bead backbone, '
        'short of the HYi7 sample-index sequence. '
        'The 10-cycle i5 read identifies the sample pool contribution.</p>',
        info(plan.limitation),
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              plan.read_uses, plan.acquired_roles,
                              unplaced_reads=plan.unplaced_reads,
                              acquisition_unspecified=plan.acquisition_unspecified,
                              unassigned_roles=plan.unassigned_roles,
                              read_length_basis=plan.read_length_basis),
        panel(duplex_rows(plan.library, label="representative indexed duplex"), cls="long",
              caption="Published paired-end library with the split-pool cell barcode "
                      "beside the s7 end and sample index on the P5 side."),
        '<h2>From accessible chromatin to a cell-barcoded library</h2>',
        '<p>Tagmentation precedes droplet partitioning. The released bead primer '
        'copies the s7-bearing strand and carries its three barcode blocks into '
        'the product. Bulk PCR completes the library, then fragment selection '
        'determines what enters the sequencing pool.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("tagmented_chromatin", "nuclei"), ("productive_droplets", "tagged_nuclei_in_pcr_mix"),
            ("linear_product", "productive_droplets"),
            ("amplified_library", "hyi7_extended"), ("library", "amplified_library"),
        )),
        '<details><summary>Oligo orders and sequencing-primer placement</summary>',
        oligos(), sequencing(plan),
        '<p>Supplementary file 2 also shows an earlier single-ended scheme with '
        'custom primers. The published run uses the paired-end scheme shown here.</p>',
        '</details></main>'
    ])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
