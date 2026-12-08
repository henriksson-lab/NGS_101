#!/usr/bin/env python3
"""Build the HeLa protein-footprinting PIP-seq readout page."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations

OUT = HERE.parent / "protein-pip-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    library = graph.sequencing["bound_ss_library"].library
    return "\n".join((
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        '<p>Sequenced RNA fragments show where cleavage was resisted. Protein '
        'protection is inferred by comparing the footprint library with a matched '
        'digestion control in which proteins were removed first.</p>',
        '<section id="sequencing-readout"><h2>Sequencing readout</h2>',
        sp.read_spec_table(chem.READ_SPECS),
        panel(duplex_rows(library, label="v1.5 reference"), cls="long",
              caption="INFERRED — the RNA-derived insert lies between the copied "
                      "Small RNA v1.5 adapters. The 50-base HiSeq 2000 Read 1 supplies "
                      "the strand-specific fragment sequence. The exact study primer "
                      "stock, sequencing landing, and index or lane layout remain open."),
        '</section>', '<h2>Retained molecular route</h2>',
        '<p>The displayed branch applies single-strand-specific RNase to the '
        'protein-bound sample. The isolated RNA fragments receive 3′ and 5′ '
        'adapters, are copied into cDNA, and are amplified. DSN normalization '
        'depletes rapidly reannealing duplexes before sequencing.</p>',
        '<p>The study also uses double-strand-specific RNase. Each nuclease has '
        'its own protein-removed control and each branch is sequenced separately.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("bound_ss_digest_out", "bound_ss"),
                                          ("bound_ss_library", "bound_ss_isolate_out"))),
        '<details><summary>Conditional adapter and primer evidence, and read-depth discrepancy</summary>',
        info(chem.CAVEAT), info(chem.SEQUENCING_UNAVAILABLE),
        render_annotations(graph, AnnotationSlot.INTRO, collapse_detail_views=True),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '<h3>Reference oligo orders</h3><seq>', *oligo_rows(chem.oligos()), '</seq>',
        '</details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
