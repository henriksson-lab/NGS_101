#!/usr/bin/env python3
"""Build a sequencing-first view of the NAI-N3 icSHAPE library."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels, strand_row
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "icshape.html"


def render() -> str:
    graph = chem.protocol_graph()
    return assemble_page(graph, (
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        '<p>The NAI-N3 branch reads where reverse transcription stops on chemically marked RNA.</p>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table(chem.READ_SPECS,
                           "Step 68 recommends single-end sequencing. The pipeline removes "
                           "the 13-base prefix before alignment and applies an offset to "
                           "the mapped RT stop to infer the adduct coordinate."),
        panel([strand_row(chem.FINAL_LIBRARY)], cls="long",
              caption="Reported library components; native primer landings and strand structure remain open"),
        AnnotationSlot.SEQUENCING,
        '<h2>From the RNA adduct to a circular cDNA template</h2>',
        '<p>Click labeling makes the RNA adduct eligible for affinity capture. '
        'The RT primer contributes the inline identifiers. RT occurs before '
        'streptavidin enrichment. RNA digestion and elution recover cDNA, whose '
        'original 5′ phosphate enables circularization before Solexa PCR.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("ligated", "repair_out"),
                        ("bound", "rna_page_column_out"),
                        ("circle", "cdna_page_column_out"),
                        ("pcr_library", "circle_cleanup_out")),
        ),
        '<details><summary>Circle contact, branch limits and oligo orders</summary>',
        info(chem.CAVEAT),
        *(markup for _, markup in chem.TOPOLOGY_PANELS),
        '<seq>', *oligo_rows(chem.oligos()), '</seq>', '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
