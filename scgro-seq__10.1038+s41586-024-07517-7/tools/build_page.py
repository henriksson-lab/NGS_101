#!/usr/bin/env python3
"""Build the scGRO-seq nascent-transcription readout page."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations

OUT = HERE.parent / "scgro-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    return "\n".join((
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true">',
        '<h1>scGRO-seq — single-cell sequencing of nascent RNA</h1>',
        info(chem.SOURCE),
        '<p>The genomic alignment of nascent RNA records engaged transcription. '
        'Read 1 carries the cell and molecule identifiers used to count it.</p>',
        '<section id="sequencing-readout"><h2>Sequencing readout</h2>',
        sp.read_spec_table(chem.READ_SPECS),
        '<p>Read 1 and Read 2 sequence the RNA-derived insert. Processing trims '
        'adapters, then extracts the cell barcode and UMI from the start of Read 1. '
        'The two eight-cycle index reads carry sample indexes. Exact primer '
        'contacts and native index sequences remain unassigned.</p>',
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '</section>', '<h2>Retained molecular route</h2>',
        '<p>The short nuclear run-on leaves a clickable RNA terminus. The selected '
        'design 3 adapter attaches a 10-base cell barcode and a 5-base UMI before '
        'the wells are pooled. Fragmentation and reverse transcription preserve '
        'the labeled RNA region in cDNA. Gel selection and DASH reduce the empty-adapter '
        'background before the retained library is indexed.</p>',
        '<p>Supplementary Table 9 lists six final PCR cycles with separate annealing '
        'and extension. The main Methods call this a two-step program.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("labelled_rna", "engaged_complexes"),
                                          ("clicked_rna", "sorted_cell"),
                                          ("fragmented_clicked_rna", "pooled_clicked_rna"),
                                          ("selected_cdna", "fragmented_clicked_rna"),
                                          ("dash_library", "cleaned_pre_library"),
                                          ("library", "dash_library"))),
        '<details><summary>Adapter design variants, oligo orders and source limits</summary>',
        info(chem.CAVEAT), handoff_section(graph),
        render_annotations(graph, AnnotationSlot.INTRO, collapse_detail_views=True),
        '<h3>Oligo orders</h3><seq>', *oligo_rows(chem.oligos()), '</seq>',
        '</details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
