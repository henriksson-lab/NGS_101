#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import microbe_seq as M
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, assemble_page

OUT = HERE.parent / "microbe-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    readout = SequencingReadout(
        "library", caption=M.FINAL_CAPTION,
        note="Table S8 prints the custom Read 1 primer. It reads the two bead barcodes "
             "first. The Index 1 and Read 2 sites are the standard Nextera sites, inferred "
             "because the Methods name only the custom Read 1 primer.",
        reads=(SourceRead("Read 1", 45, "Barcode 1, linker and barcode 2 (100-base run). "
                          "In the 300-base run Read 1 is 150 bases and continues through "
                          "the adapter into 75 genomic bases.", "extract"),
               SourceRead("Index 1 (i7)", M.I7_LENGTH, "Nextera i7 sample index", "demultiplex"),
               SourceRead("Read 2", "remaining", "Microbial genomic sequence", "include")),
    ).render(graph)
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p>{M.SUMMARY} Each bead carries one of 96 × 384 barcode pairs, so every read '
        'can be traced to the droplet of one microbe.</p>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From the tagmented genome to the sequencing library</h2>',
        '<p>The released bead primer copies the S5 end of each tagmented fragment, and the '
        'RNS primer copies the S7 end. Bulk PCR then adds P5 on the Read 1 site and a '
        'Nextera i7 index on the S7 end.</p>',
        AnnotationSlot.BEFORE_WORKFLOW,
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("library", "gap_filled"),)),
        AnnotationSlot.AFTER_WORKFLOW,
        readout,
        '<details><summary>Read layouts in both published run configurations</summary>',
        AnnotationSlot.SEQUENCING, info(M.SEQUENCING_ENDING), '</details>',
        AnnotationSlot.INTRO,
        '</main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
