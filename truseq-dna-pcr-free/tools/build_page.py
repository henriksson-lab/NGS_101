#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_views import assemble_page

OUT = HERE.parent / "truseq-dna-pcr-free.html"


def render():
    graph = M.protocol_graph()
    library = graph.materials["library"]
    return assemble_page(graph, (
        head(M.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{M.TITLE}</h1>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        info(M.SOURCE),
        '<p>TruSeq attaches indexed forks to selected genomic DNA fragments for clustering '
        'without library amplification.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS, M.READ_SPECS_NOTE),
        panel(library.state.rows(), cls="long",
              caption="Inferred clustering substrate. The v22 CD reference locates physical "
                      "eight-base i5 and i7 windows. Read starts and instrument cycles remain open."),
        '<h2>How fragmented DNA acquires the indexed forks</h2>',
        '<p>End repair blunts the sheared fragments. Two bead selections retain a '
        'size interval. Opposing 3′ dA ends accept the 3′ dT adapter ends. '
        'The v00 workflow and v22 CD adapter reference are different revisions.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("repair_product", "shear_product"),
            ("lower_cutoff_kept", "repair_product"),
            ("sealed", "lower_cutoff_kept"),
        )),
        '<details><summary>CD adapter orders and sequencing scope</summary>',
        f'<p>{M.CAVEAT}</p><p>{M.SEQUENCING_ENDING}</p>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        '</details></div>',
    ), collapse_detail_views=True)


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
