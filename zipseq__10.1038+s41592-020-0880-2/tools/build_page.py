#!/usr/bin/env python3
"""Build ZipSeq host gene-expression and zipcode readouts."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import zipseq as M
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, assemble_page

OUT = HERE.parent / "zipseq.html"


def render() -> str:
    graph = M.protocol_graph()
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        AnnotationSlot.INTRO,
        '<h2>From spatial labeling to the two sequencing libraries</h2>',
        '<p>Photo-uncaging exposes the anchor for Zipcode 1 docking. A bead primer '
        'copies the polyadenylated zipcode and a separate bead primer copies RNA in '
        'the same partition. Both products carry the partition’s cell barcode. '
        'The SPRI split sends short zipcode copies and transcript cDNA into separate '
        'index PCRs before pooling. The transcript branch takes a ligated adapter. '
        'The zipcode branch uses CITE-class primers.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("hybridize_out", "coat_wash_out"),
                        ("rt_out", "occupied"),
                        ("sequencing_pool", "amplified")),
        ),
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        f'<h3>{M.HEADINGS[0]}</h3>',
        SequencingReadout("loaded_rna_component", caption="Inferred GEX library for the tumor v3 preparation",
                          note="Read 1 starts at the bead barcode. Read 2 starts in cDNA at the ligated end. "
                               "Index 1 starts at the eight-position v3 index.").render_library(graph),
        f'<h3>{M.HEADINGS[1]}</h3>',
        SequencingReadout(
            "loaded_zip_component", caption="Inferred ZIP1 library with SI-PCR and Small RNA RPI ends",
            note="The Read 1 contact enters the bead barcode and UMI. The spatial barcode "
                 "is carried between the poly(dT) tract and the distinct Small RNA arm.",
        ).render_library(graph),
        '</section>',
        '<details><summary>Source scope, oligo orders and supporting diagrams</summary>',
        info(M.CAVEAT), AnnotationSlot.AFTER_WORKFLOW,
        '<seq>', *oligo_rows(M.oligos()), '</seq>', '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
