#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_views import assemble_page

OUT = HERE.parent / "safe-seqs.html"


def render():
    graph = M.protocol_graph()
    plan = graph.sequencing["library"]
    return assemble_page(graph, (
        head(M.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{M.TITLE}</h1>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        info(M.SOURCE),
        '<p>This Safe-SeqS assay groups reads of a native human CTNNB1 interval '
        'by an identifier added to each original template strand.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              plan.read_uses, plan.acquired_roles),
        '<p>The GA IIx study used 36–73 bases across its assays. The cycle '
        'counts for this CTNNB1 run remain unassigned.</p>',
        panel(duplex_rows(plan.library, label="CTNNB1 library"), cls="long",
              caption="Custom Read 1 enters from the 14-base UID side, then reads the target. "
                      "The custom index read reports the six-base experiment index near P7."),
        '<h2>How one template yields a UID family</h2>',
        '<p>The UID-bearing primer adds its tag during the first two PCR cycles. '
        'Exonuclease I removes unused primers before universal PCR amplifies '
        'families with the original identifier and adds the experiment index.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("uid_assigned", "target_dna"),
            ("amplified", "primer_cleared"),
            ("excised_band", "column_eluate"),
        )),
        '<details><summary>Original oligo orders, custom primer contacts and source scope</summary>',
        f'<p>{M.CAVEAT}</p><seq>',
        *oligo_rows(M.oligos()),
        '</seq>',
        sp.section(plan.library, plan.primers, intro=M.SEQUENCING_INTRO,
                   required_roles=plan.acquired_roles, show_read_content=False),
        '</details></div>',
    ), collapse_detail_views=True)


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
