#!/usr/bin/env python3
"""Build a sequencing-first view of original mouse single-cell RRBS."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import scrrbs as M
import seqprimers as sp
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "scrrbs.html"


def render() -> str:
    graph = M.protocol_graph()
    final = graph.materials["qc_released_library"].state
    host = {"mouse genomic daughters", "mouse genomic daughter insert complement"}
    companions = tuple(key for key in final.strands if key not in host)
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p><a href="{M.NOTES}">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS, M.READ_SPECS_NOTE),
        panel(final.rows(omit=companions), cls="long",
              caption="Representative indexed mouse library. Adapter ends and index position remain unassigned."),
        '<p>Paired-end HiSeq 2000 reads report the converted insert. Mouse '
        'alignments supply the genomic C/T calls. The separately spiked '
        'unmethylated lambda DNA estimates conversion. No-cell controls '
        'were prepared as separate libraries.</p>',
        '<h2>From the MspI fragment to the selected library</h2>',
        '<p>MspI cleavage defines the starting fragment boundaries. Fill-in and '
        'dA tailing prepare the adapter junction. Premethylated adapters '
        'are present during conversion. Uracil in the recovered originals '
        'is copied as thymine during PCR. Gel selection retains the '
        '200–500 bp library interval.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("mspi_fragments", "released"),
                        ("ligated", "mspi_fragments"),
                        ("converted", "ligated"),
                        ("column_desulfonated", "column_bound"),
                        ("first_pcr", "purified"),
                        ("amplified", "second_template")),
        ),
        '<details><summary>Native primer limits and the separate 2015 PCR reference</summary>',
        info(M.CAVEAT), AnnotationSlot.AFTER_WORKFLOW, '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
