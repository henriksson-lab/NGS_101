#!/usr/bin/env python3
"""Build the commercial SureCell WTA 3′ schematic."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import surecell as S
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_views import SequencingReadout

OUT = HERE.parent / "surecell-wta3.html"


def render() -> str:
    graph = S.protocol_graph()
    readout = SequencingReadout(
        "library", caption="Inferred N712 PBMC library with a same-kit supported P5-side arm",
        after_html="<p>The candidate Read 1 contact leads into the variable phase and three six-base "
                   "cell-barcode blocks and an eight-base UMI. The 68-base barcode read "
                   "from the selected deposited run confirms this arrangement.</p>",
    )
    return "\n".join([
        head("SureCell WTA 3′ library chemistry"),
        '<div class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true">',
        '<h1>SureCell WTA 3′ for ddSEQ</h1>',
        info('Illumina <a href="https://support.illumina.com/content/dam/illumina-support/'
             'documents/documentation/chemistry_documentation/surecell/'
             'surecell-wta-3-pbmc-demonstrated-protocol_1000000044179-00.pdf">'
             'SureCell WTA 3′ demonstrated PBMC protocol</a> (2017).'),
        '<p>The selected human PBMC preparation uses the N712 library arm supported '
        'by a matched NextSeq deposit. <a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>How the bead-derived identifiers stay with the transcript</h2>',
        '<p>The poly(dT) bead oligo tags first-strand cDNA in the droplet. Tagmentation '
        'acts on the duplex. Library PCR retains the barcode-bearing fragment and completes '
        'both the P5 end at the bead side and the indexed P7 end.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(
                                  ("first_strand", "captured_rna"),
                                  ("double_stranded_cdna", "cleaned_first_strand"),
                                  ("tagmented_cdna", "clean_cdna"),
                                  ("library", "stopped_tagmentation"),
                              )),
        readout.render(graph),
        '<p class="research-notes"><a href="01_surecell-wta3.html">Research notes</a></p>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
