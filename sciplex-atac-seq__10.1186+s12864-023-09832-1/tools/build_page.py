#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, assemble_page

OUT = HERE.parent / "sciplex-atac-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    atac_id = "atac_sequencing_pool"
    hash_id = "hash_sequencing_pool"
    atac_reads = (
        SourceRead("Read 1", 51, "Genomic accessibility fragment", "include"),
        SourceRead("Index 1 (i7)", "8 + 27 dark + 10", "Tn5 index T7, then PCR index P7", "extract"),
        SourceRead("Index 2 (i5)", "10 + 21 dark + 8", "PCR index P5, then Tn5 index T5, as reported", "extract"),
        SourceRead("Read 2", 51, "Opposite genomic mate", "include"),
    )
    hash_reads = (
        SourceRead("Read 1", 18, "UMI and a 10-base index. Capture-well in the model; PCR P5 in the paper.", "extract"),
        SourceRead("Index 1 (i7)", 10, "PCR index P7", "extract"),
        SourceRead("Index 2 (i5)", 10, "PCR P5 in the model; capture-well in the paper.", "extract"),
        SourceRead("Read 2", "≥16", "Sample hash", "extract"),
    )
    atac_route = workflow_from_protocol_graph(
        graph, atac_id, stop_steps=frozenset({"firstwell"}),
        omit_unchanged=frozenset({"stop", "column_bind", "column", "gel_run", "atac_qc_split"}),
    )
    hash_route = workflow_from_protocol_graph(
        graph, hash_id, stop_steps=frozenset({"gel"}),
        omit_unchanged=frozenset({"hash_qc_split"}),
    )
    atac_view = SequencingReadout(
        atac_id,
        caption="Inferred ATAC library from the genomic gel fraction",
        note="The custom primers read the genomic insert and the indexes on each adapter arm.",
        reads=atac_reads,
    )
    hash_view = SequencingReadout(
        hash_id,
        caption="Inferred 199-bp hash library from the separate gel band",
        note="Standard Nextera contacts read the UMI, sample hash and barcode regions.",
        reads=hash_reads,
    )
    return assemble_page(graph, (
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE), info(chem.SUMMARY),
        '<p><a href="#sequencing-readout">Sequencing readout</a></p>',
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW,
        '<h2>From indexed wells to separate ATAC and hash libraries</h2>',
        '<p>The first well adds indexes to genomic fragments by tagmentation and '
        'to hash molecules by extension of a separate capture primer. The second '
        'well supplies P5 and P7 ends and two PCR-well indexes to both products. '
        'The sequence models show the transferred ends and a full hash capture.</p>',
        workflow_panel(atac_route, caption="Shared capture, tagmentation and PCR, then ATAC recovery"),
        workflow_panel(hash_route, caption="Hash library recovery from the short gel band"),
        '<details><summary>Full preparation, diagnostic aliquots and other material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<h3>ATAC library</h3>', atac_view.render_library(graph),
        '<h3>Hash library</h3>', hash_view.render_library(graph),
        '</section>', AnnotationSlot.SEQUENCING,
        '<details><summary>Published and linked-protocol differences</summary>',
        info(chem.CAVEAT), AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '<details><summary>Oligo orders and reported sequencing primers</summary><seq>',
        *oligo_rows(chem.oligos()), '</seq></details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '</main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
