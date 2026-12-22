#!/usr/bin/env python3
from pathlib import Path
import sys

H = Path(__file__).resolve().parent
sys.path[:0] = [str(H), str(H.parents[1] / "lib")]

import chem
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, assemble_page

OUT = H.parent / "meta3c.html"

def render():
    graph = chem.protocol_graph()
    return assemble_page(graph, (
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE), info(chem.SUMMARY), info(chem.CAVEAT),
        '<p><a href="#sequencing-readout">Sequencing readout</a></p>',
        AnnotationSlot.INTRO,
        '<h2>From the recovered 3C DNA to the selected library</h2>',
        protocol_graph_panels(graph, cls="long",
                              first_view=(("sequencing_library", "sheared_three_c"),)),
        SequencingReadout("sequencing_library", note=chem.SEQUENCING_INTRO,
                          caption=chem.FINAL_CAPTION, reads=chem.READ_SPECS,
                          after_html=info(chem.SEQUENCING_ENDING)),
        '<details><summary>Published custom adapter orders</summary><seq>',
        *(f'<p>{oligo}</p>' for oligo in chem.oligos()),
        '</seq></details>',
        '</div>',
    ))


if __name__ == "__main__":
    html = render()
    OUT.write_text(html, encoding="utf-8")
    print(f"wrote {OUT}")
