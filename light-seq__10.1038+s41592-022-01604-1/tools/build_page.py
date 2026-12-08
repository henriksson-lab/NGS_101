#!/usr/bin/env python3
"""Build a sequencing-first schematic for the retinal-layer Light-Seq route."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations, sequencing_limitation
from seqprimers import diagram, read_content_table

OUT = HERE.parent / "light-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    plan = graph.sequencing["library"]
    mates = tuple(primer for primer in plan.primers if primer.role in plan.acquired_roles)
    index_primers = tuple(primer for primer in plan.primers if primer.role in plan.unassigned_roles)
    return "\n".join((
        head(chem.TITLE),
        '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<h2>Sequencing readout</h2>',
        '<p>The pooled mouse retinal-layer library was sequenced on NovaSeq 6000. '
        'The authors use Read 1 to extract the 12-base UMI and six-base retinal-layer '
        'barcode, then align up to 40 transcript bases. Read 2 approaches the insert '
        'from the tagmented end.</p>',
        read_content_table(
            plan.library, plan.primers, plan.read_lengths, plan.read_uses,
            acquired_roles=plan.acquired_roles, unassigned_roles=plan.unassigned_roles,
        ),
        '<p>Both mates are present in all 8,192 sampled spots from '
        '<a href="https://www.ncbi.nlm.nih.gov/sra/SRX16359039">SRR20325843</a>, '
        'with 90 deposited bases in Read 1 and 32 in Read 2. At the expected barcode '
        'offset, the sequence after the barcode constant varies, so the diagram leaves '
        'that junction symbolic.</p>',
        diagram(plan.library, mates, caption=f"INFERRED — {chem.FINAL_CAPTION}"),
        sequencing_limitation(plan),
        '<p>The author protocol reports weak custom i5 sequencing on NovaSeq and '
        'uses distinct i7 indexes for demultiplexing. The index pair in the diagram '
        'is an oligo-table example.</p>',
        '<h2>How the library is built</h2>',
        '<p>Light links each layer’s DNA barcode to an in-situ cDNA docking site. '
        'RNase H frees the linked DNA. Bst copies across the junction into one strand '
        'carrying both the transcript and barcode. PCR produces the duplex that '
        'is tagmented, indexed and selected for sequencing.</p>',
        protocol_graph_panels(
            graph, cls="long", collapse_precursors=True,
            first_view=(("founding_duplex", "tailed"),
                        ("tagged", "amplicon"),
                        ("library", "index_extended")),
        ),
        render_annotations(graph, AnnotationSlot.INTRO),
        '<details><summary>Index-primer positions and oligo orders</summary>',
        diagram(plan.library, index_primers, caption="Compatible index primers for the example library"),
        '<seq>', *oligo_rows(chem.oligos()), '</seq>',
        '</details>',
        '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
