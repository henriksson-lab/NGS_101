#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_views import SequencingReadout, assemble_page, handoff_section

OUT = HERE.parent / "disco.html"


def render() -> str:
    graph = M.protocol_graph()
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2>From one paired cell and bead to the selected RNA library</h2>',
        '<p>The inferred SeqB bead oligo contributes the cell barcode and UMI. '
        'SMART PCR copies the cDNA. Tn5 adds a Nextera B arm at an internal cut, '
        'and gap filling makes the complementary strand. The final PCR pair '
        'amplifies fragments that retain the bead end.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("switched_cdna", "captured_beads"),
            ("amplified_cdna", "eluted_beads"),
            ("tagmented", "purified_cdna"), ("library", "tagmented"),
        )),
        SequencingReadout(
            "library", caption="Inferred DisCo bead-end library from the bench preparation",
            note="Read 1 covers the 12-base cell barcode and 8-base UMI. Read 2 starts in cDNA from "
                 "the Nextera end. The Ad2 sample index varies across the printed primer family and "
                 "its sequencing acquisition remains unassigned.",
        ).render(graph),
        '<details><summary>Oligo orders and bench preparation variants</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        info(M.CAVEAT), handoff_section(graph),
        '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
