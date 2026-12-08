#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import music
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations

OUT = HERE.parent / "music.html"


def render() -> str:
    graph = music.protocol_graph()
    graph.require_publishable()
    parts = [
        head(music.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{music.TITLE}</h1>', info(music.SOURCE),
        f'<p class="research-notes"><a href="{music.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Both analyte classes share a NovaSeq run. Read 1 records the 16-base GEM '
        'complex barcode and the adjacent 12-base UMI. The 8-base i7 index completes '
        'the complex identity. Read 2, at 150 bases, enters cell-barcode rounds 3, 2 '
        'and 1, then reads the analyte linker and RNA- or DNA-derived insert. '
        'Reads sharing cell and complex identifiers describe the associated molecules.</p>',
    ]
    for material_id, final in zip(("rna_library", "dna_library"), music.FINAL_LIBRARIES, strict=True):
        heading, _, _, caption, _ = final
        plan = graph.sequencing[material_id]
        rows = duplex_rows(plan.library, label="library")
        parts.extend((
            f'<h3>{heading}</h3>',
            panel(rows, cls="long", caption=caption),
            sp.read_content_table(
                plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                plan.acquired_roles, read_length_basis=plan.read_length_basis,
            ),
        ))
    parts.extend((
        '<h2>From the analyte linkers to the indexed MUSIC library</h2>',
        '<p>RNA and dA-tailed genomic DNA receive different linkers in the nucleus. '
        'Three split-pool ligations add the cell identity. Once complexes are released, '
        'the same poly(dT) primers copy poly(A)-tailed RNA and the DNA linker’s '
        'poly(A) arm. PCR adds the i7 index to each aliquot. The pooled RNA- and '
        'DNA-derived products are size-selected together.</p>',
        info('The published DNA-linker duplex counts differ. The printed strands '
             'pair over 15 bases and leave one 3′ dT, which is the geometry shown here.'),
        info('The library diagrams show linker regions with the lengths derived from '
             'the oligo orders. The complete precursor PCR contacts and the role of '
             'the Bst 3.0 incubation remain open.'),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("rna_linked", "rna_5p"),
            ("dna_linked", "tail_washed_2"),
            ("cell_indexed_3", "linker_5p"),
            ("first_strand", "released_complexes"),
            ("rna_amplicons", "bst_cleaned"),
            ("rna_library", "pooled_libraries"),
        )),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '<details><summary>Computed sequencing primer sites</summary>',
    ))
    for material_id, final in zip(("rna_library", "dna_library"), music.FINAL_LIBRARIES, strict=True):
        heading, _, _, _, intro = final
        plan = graph.sequencing[material_id]
        parts.append(sp.section(
            plan.library, plan.primers, heading=heading, intro=intro,
            required_roles=plan.required_roles, read_lengths=plan.read_lengths,
            read_uses=plan.read_uses, show_read_content=False,
        ))
    parts.extend((
        '</details>',
        '<details><summary>Linker, barcode and PCR oligo orders</summary><seq>',
        *oligo_rows(music.oligos()), '</seq></details>',
        '<details><summary>Linker discrepancy and source provenance</summary>',
        info(music.CAVEAT), handoff_section(graph),
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '</details>',
        '</main>',
    ))
    return "\n".join(parts)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
