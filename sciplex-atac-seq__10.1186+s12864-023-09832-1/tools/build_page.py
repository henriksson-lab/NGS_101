#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "sciplex-atac-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    atac = graph.sequencing["atac_sequencing_pool"]
    hashes = graph.sequencing["hash_sequencing_pool"]

    # Published Methods, Sequencing. Index dark cycles are in the run recipe,
    # while the graph keeps the count of acquired bases.
    atac_content = {
        "Read 1": "Genomic accessibility fragment",
        "Index 1 (i7)": "Tn5 barcode T7, then PCR barcode P7",
        "Index 2 (i5)": "PCR barcode P5, then Tn5 barcode T5",
        "Read 2": "Opposite mate of the genomic fragment",
    }
    atac_cycles = dict(atac.read_lengths, **{
        "Index 1 (i7)": "8 + 27 dark + 10",
        "Index 2 (i5)": "10 + 21 dark + 8",
    })
    hash_content = {
        "Read 1": "UMI and a 10-base barcode. PCR P5 versus capture-well identity disputed.",
        "Index 1 (i7)": "PCR barcode P7",
        "Index 2 (i5)": "10-base barcode. Capture-well versus PCR P5 identity disputed.",
        "Read 2": "Sample hash ID",
    }
    hash_cycles = dict(hashes.read_lengths, **{"Read 2": "≥16"})

    def read_table(plan, cycles, content, note):
        return sp.read_spec_table(
            tuple(sp.read_spec(role, cycles[role], content[role], plan.read_uses[role])
                  for role in plan.acquired_roles), note)

    library_views = []
    for terminal, title in (
        ("atac_sequencing_pool", "ATAC library"),
        ("hash_sequencing_pool", "Hash library"),
    ):
        library_views.append(panel(graph.materials[terminal].state.rows(), cls="long", caption=title))

    return assemble_page(graph, (
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE), info(chem.SUMMARY),
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        AnnotationSlot.INTRO, '<h2>Sequencing readout</h2>',
        '<h3>ATAC library · custom Illumina recipe</h3>',
        read_table(atac, atac_cycles, atac_content,
                   "Each index read acquires 18 bases. Complete primer landing is unresolved."),
        '<h3>Hash library · standard Illumina recipe</h3>',
        read_table(hashes, hash_cycles, hash_content,
                   "The published Read 1 and Index 2 barcode assignments conflict with the "
                   "compatible layout inferred from the printed capture oligo."),
        AnnotationSlot.SEQUENCING, f'<div class="caveat">{chem.CAVEAT}</div>',
        AnnotationSlot.BEFORE_WORKFLOW, '<h2>Library preparation</h2>',
        protocol_graph_panels(graph),
        '<details><summary>Supporting molecular views and final libraries</summary>',
        AnnotationSlot.AFTER_WORKFLOW, *library_views, '</details>',
        '<details><summary>Oligo orders and reported sequencing primers</summary><seq>',
        *oligo_rows(chem.oligos()), '</seq></details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
