#!/usr/bin/env python3
"""Build a retained-promoter view of LAST-seq."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import last_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_views import assemble_page

OUT = HERE.parent / "last-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    terminal, = graph.sequencing
    topology = M.BC2_HAIRPIN_TOPOLOGY.folded_panel(
        "Published BC2 is a representative barcode member. The terminal arms form the "
        "stem. The PCR handle, T7 promoter, eight-base UMI and six-base cell barcode "
        "occupy the loop. The leading 17 bases remain available for the rU-dT module."
    )
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        f'<div class="caveat">{M.CAVEAT}</div>',
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS, M.SEQUENCING_INTRO + " " + M.READ_SPECS_NOTE),
        '<h2>Library preparation</h2>',
        '<p>The first view starts after T7 promoter installation. The earlier capture '
        'primer assembly puts the eight-base UMI, six-base well barcode and closing arm '
        'on the hairpin. IVT copies that interval into the amplified RNA. Random priming '
        'during aRNA reverse transcription supplies the opposite read end.</p>',
        protocol_graph_panels(graph, first_view=((terminal, "install_promoter_out"),)),
        '<details><summary>Capture-hairpin topology and full oligo orders</summary>',
        topology, '<seq>', *oligo_rows(M.oligos()), '</seq>',
        sp.section(M.FINAL_LIBRARY, M.SEQ_PRIMERS, required_roles=(),
                   acquisition_unspecified=True, show_read_content=False, intro=M.FINAL_CAPTION),
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
