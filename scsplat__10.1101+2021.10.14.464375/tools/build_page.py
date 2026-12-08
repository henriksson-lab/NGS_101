#!/usr/bin/env python3
"""Build a retained-strand scSPLAT workflow and reported acquisition."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import HandoffSection, assemble_page

OUT = HERE.parent / "scsplat.html"


def render() -> str:
    graph = M.protocol_graph()
    terminal, = graph.sequencing
    plan = graph.sequencing[terminal]
    library = plan.library
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p><a href="#sequencing-readout">Sequencing readout</a> · '
        f'<a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS, M.SEQUENCING_ENDING),
        panel(duplex_rows(library, label="library", unpaired=unpaired),
              caption="scSPLAT duplex with source-defined internal regions and unresolved outer ends"),
        '<h2>How converted DNA acquires the cell barcode and both library ends</h2>',
        '<p>Copying from the SSO_H random primer adds the six-base inline cell barcode before '
        'pooling. Denaturation releases the copied strand for splinted ligation of the opposite '
        'adapter. The pooled PCR adds the outer indexes.</p>',
        '<p>The published Methods give two names for the adapter partner. '
        'The diagram uses the printed ss1b sequence from the oligo table.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("barcoded", "converted"),
            ("single_strand", "pooled"),
            ("ligated", "single_strand"),
            ("amplified", "ligated_clean"),
        )),
        '<details><summary>Companion snmC-seq2 library in the NovaSeq lane</summary>',
        HandoffSection(), '</details>',
        '<details><summary>Full oligo orders and outer-end evidence</summary>',
        AnnotationSlot.INTRO,
        f'<div class="caveat">{M.CAVEAT}</div><seq>',
        *oligo_rows(M.oligos()), '</seq></details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
