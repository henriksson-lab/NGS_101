#!/usr/bin/env python3
"""Build native RAGE-Seq library paths and source-qualified readouts."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_views import assemble_page

OUT = HERE.parent / "rage-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    readouts = []
    for endpoint, (heading, _, _, _, _) in zip(
        ("long_loaded", "expression_loaded"), M.FINAL_LIBRARIES, strict=True,
    ):
        readouts.extend((
            f'<h3>{heading}</h3>',
            sp.read_spec_table(M.READ_SPECS[heading], graph.sequencing[endpoint].limitation),
        ))
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        f'<div class="caveat">{M.CAVEAT}</div>',
        '<h2>Sequencing readout</h2>', *readouts,
        '<h2>Library preparation</h2>',
        '<p>The 16-base cell barcode and 10-base UMI come from the upstream Chromium 3′ v2 '
        'cDNA preparation. Both branches retain those identifiers after the same-sample split. '
        'The view starts at the reamplified capture input and the fragmented expression aliquot.</p>',
        protocol_graph_panels(graph, first_view=(
            ("long_loaded", "capture_input"), ("expression_loaded", "expression_fragments"),
        )),
        '<details><summary>Full oligo orders</summary><seq>',
        *oligo_rows(M.oligos()), '</seq></details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
