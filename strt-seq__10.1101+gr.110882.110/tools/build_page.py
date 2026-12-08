#!/usr/bin/env python3
"""Build a sequencing-first view of original STRT-seq."""
from pathlib import Path

from page_parts import oligos, preamble, protocol_graph, sequencing
import strt
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head
from protocol_views import assemble_page

OUT = Path(__file__).resolve().parents[1] / "strt-seq.html"


def render() -> str:
    graph = protocol_graph()
    plan = graph.sequencing["loaded_strt_library"]
    return assemble_page(graph, (
        head("STRT-seq library chemistry"), preamble(strt.STRT, complete=True),
        sequencing(strt.STRT),
        panel(duplex_rows(plan.library, label="STRT library"), cls="long",
              caption="Representative library with the cell barcode at the retained transcript 5′ end"),
        '<h2>From the barcoded template switch to the retained 5′ fragment</h2>',
        '<p>The template-switch oligo supplies the six-base cell barcode. After '
        'fragmentation and P2 attachment, SalI releases material from the original '
        'oligo(dT) end. Library PCR uses the retained template-switch end.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("template_switched_cdna", "mrna"),
                        ("p2_ligated_fragments", "wash_da_tail_kept"),
                        ("tso_end_fragments", "p2_ligated_fragments"),
                        ("unselected_library", "washed_fragments")),
        ),
        '<details><summary>Oligo orders</summary>', oligos(strt.STRT), '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
