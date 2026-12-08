#!/usr/bin/env python3
"""Build a retained-promoter view of LAST-seq."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import last_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_views import assemble_page

OUT = HERE.parent / "last-seq.html"


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    topology = M.BC2_HAIRPIN_TOPOLOGY.folded_panel(
        "Published BC2 is a representative barcode member. The terminal arms form the "
        "stem. The PCR handle, T7 promoter, eight-base UMI and six-base cell barcode "
        "occupy the loop. The leading 17 bases remain available for the rU-dT module."
    )
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>',
        info(M.SOURCE), info(M.SUMMARY),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Read 1 uses 50 cycles and enters the transcript-derived insert. Read 2 carries the '
        'eight-base UMI, six-base cell barcode and 11-base closing arm in its 25 cycles. '
        'The separate technical sample-index acquisition remains open.</p>',
        sp.read_spec_table(M.READ_SPECS, M.SEQUENCING_INTRO + " " + M.READ_SPECS_NOTE),
        panel(M.final_rows(), cls="long", caption=M.FINAL_CAPTION),
        '<p>The Methods and final-library figure show different PCR primer families. '
        'The figure supplies the endpoint reference. Table S3 also prints the same '
        'sequence for cell barcodes BC5 and BC7, while the view uses BC2.</p>',
        '<h2>Retained molecular route</h2>',
        '<p>The joined capture primer carries a T7 promoter, UMI and well barcode. '
        'The view starts with the promoter-bearing native RNA. IVT copies the tagged '
        'interval into aRNA before random-primed reverse transcription establishes '
        'the opposite read end.</p>',
        protocol_graph_panels(graph, collapse_precursors=True,
                              first_view=(("amplified_library", "install_promoter_out"),)),
        '<details><summary>Capture-hairpin topology and full oligo orders</summary>',
        topology, '<seq>', *oligo_rows(M.oligos()), '</seq>',
        f'<p>{M.CAVEAT}</p>',
        sp.section(M.FINAL_LIBRARY, M.SEQ_PRIMERS, required_roles=(),
                   acquisition_unspecified=True, show_read_content=False, intro=M.FINAL_CAPTION),
        '</details>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
