#!/usr/bin/env python3
"""Build the native EM-seq v2 library schematic."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import emseq as M
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, assemble_page

OUT = HERE.parent / "nebnext-em-seq-v2.html"


def render() -> str:
    graph = M.protocol_graph()
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        AnnotationSlot.INTRO,
        '<h2>How the sample gains its methylation readout</h2>',
        '<p>This view follows the 0.1–10 ng sample route. End preparation leaves opposed '
        '3′ dA overhangs. The shown adaptor contact is inferred from that end. '
        'Protection modifies 5mC and 5hmC before deamination changes unmodified C to U '
        'on the original strands. PCR copies that U as T in cytosine orientation and '
        'adds the sample indexes before bead recovery.</p>',
        '<p>Unmethylated lambda, CpG-methylated pUC19 and the carrier added after ligation '
        'are drawn in their own labelled groups.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True, first_view=(
            ("adapted", "fragmented"),
            ("protected", "carrier_added"),
            ("pcr_cleanup_retained", "protected_cleanup_retained"),
        )),
        '<details><summary>Representative cytosine conversion and index windows</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        SequencingReadout(
            'library', caption=M.FINAL_CAPTION,
            note='Candidate Read 1 and Read 2 contacts enter opposite sides of the converted insert. '
                 'In cytosine orientation, protected 5mC and 5hmC read as C. Unmodified C reads as T. '
                 'The LV UDI pair supplies the inferred eight-base index windows. The selected well, '
                 'ordered primers and any intervening bases outside the print-defined intervals remain open.'),
        '</div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
