#!/usr/bin/env python3
"""Build a sequencing-first view of the snRandom-seq library."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import snrandom_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "snrandom-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    library = graph.sequencing["sequencing_stock"].library
    unpaired = tuple(part.name + "'" for part in library if part.is_role_token())
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p><a href="{M.NOTES}">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS, "Published NovaSeq 6000 S4 paired-end recipe. "
                           "The exact native primer landings and index allocation remain open."),
        panel(duplex_rows(library, label="retained library", unpaired=unpaired),
              cls="long", caption=M.FINAL_CAPTION),
        '<h2>From nuclear RNA to the droplet-barcoded library</h2>',
        '<p>RNA is copied inside the nucleus after genomic DNA blocking. '
        'TdT adds a variable dA tail to the cDNA. In droplets, extension from '
        'the barcoded bead primer adds the three barcode blocks and UMI. '
        'The amplified cDNA receives ND607 library ends.</p>',
        '<p>The represented Figure 2c route takes purified amplicons directly '
        'into end preparation. The library Methods call the input fragmented, '
        'and fragmentation in other preparations remains unresolved.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("cdna", "washed_block"),
                        ("tailed", "washed_rt"),
                        ("barcoded", "washed_tail"),
                        ("amplified", "preamp_founder"),
                        ("adapted", "stopped_endprep"),
                        ("library_amp", "selected")),
        ),
        '<details><summary>Source limits, PCR copy views and oligo orders</summary>',
        info(M.CAVEAT), AnnotationSlot.AFTER_WORKFLOW,
        '<seq>', *oligo_rows(M.oligos()), '</seq>', '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
