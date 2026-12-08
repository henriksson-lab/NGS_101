#!/usr/bin/env python3
"""Build DBiT-seq from retained A-coordinate cDNA."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import dbit_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import HandoffSection, assemble_page

OUT = HERE.parent / "dbit-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    terminal, = graph.sequencing
    plan = graph.sequencing[terminal]
    readout = sp.read_spec_table((
        sp.read_spec("Read 1", 100, "Transcript-derived mate used for alignment", "include"),
        sp.read_spec("Read 2", 100, "UMI and A/B spatial address; antibody/spatial barcode in the separate protein assay",
                     "extract"),
    ), "Reported 2020 HiSeq 4000 experiment. The compatible 2021 Table S2 primer "
       "scaffold does not assign that run to the depicted reference library.")
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>In the 2020 RNA experiment, the 100-base Read 1 supplies transcript '
        'sequence and the 100-base Read 2 supplies the UMI and spatial address. '
        'Two 8-base barcodes identify the intersection of the A and B tissue '
        'channels. The separate protein assay extracts antibody and spatial '
        'barcodes from Read 2.</p>',
        readout,
        panel(duplex_rows(plan.library, label="2021 Table S2 mRNA reference"), cls="long",
              caption="The later reference places the A/B address and UMI near the P7 end. "
                      "The original experiment’s exact oligo table and index acquisition remain open."),
        '<h2>From tissue RNA to the A/B-addressed cDNA</h2>',
        '<p>The 2021 implementation attaches the A barcode during reverse '
        'transcription. Splinted ligation adds B and the UMI at the crossing '
        'channel. The cDNA is copied and tagmented, and the P7-side primer '
        'selects fragments retaining barcode B.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("sealed", "tissue_rna"), ("switched", "recovered"),
            ("bead_pcr_product", "preamp_duplex"), ("tagged", "tagmentation_aliquot"),
            ("index_pcr_product", "neutralized_tagged_cdna"),
        )),
        '<details><summary>Full oligo orders and conditional primer placement</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        sp.section(plan.library, plan.primers, required_roles=(),
                   acquisition_unspecified=True, show_read_content=False, intro=M.SEQUENCING_INTRO),
        info(M.CAVEAT), AnnotationSlot.AFTER_WORKFLOW, HandoffSection(),
        '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
