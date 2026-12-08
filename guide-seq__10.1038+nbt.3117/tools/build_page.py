#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import guide_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info

OUT = HERE.parent / "guide-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    return "\n".join((
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Read 1 maps genomic sequence from the sheared end. Read 2 starts '
        'in the existing dsODN tag and reads across its junction into genomic DNA. '
        'Both mates are 151 bases. The eight-cycle Index 1 identifies a PCR barcode. '
        'The 16-cycle Index 2 contains an adapter sample barcode and the molecular '
        'index used with read sequence to group reads from the same original fragment.</p>',
        panel(duplex_rows(plan.library, label="library"), cls="long",
              caption=M.FINAL_CAPTION),
        '<p>The corrected supplement places the molecular index in the ligated '
        'adapter. The main text describes adding it during amplification. The '
        'diagram follows the corrected supplement, including its strand-specific '
        'primer labels.</p>',
        '<h2>From recovered tagged DNA to the sequencing library</h2>',
        '<p>End preparation and adapter ligation add the Read 1 arm and its '
        'indexes. Tag-anchored PCR selects molecules that contain a tag junction '
        'and supplies the Read 2 arm. Cleaned products from the two orientations '
        'are pooled for sequencing.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("adapted", "shear_cleanup_kept"),
            ("amp1_a", "flank_a"),
            ("amp2_a", "pcr1_cleanup_a_kept"),
        )),
        '<details><summary>Read table, primer placement and index interpretation</summary>',
        sp.section(plan.library, plan.primers, required_roles=plan.acquired_roles,
                   read_lengths=plan.read_lengths, intro=M.SEQUENCING_INTRO),
        '</details>',
        '<details><summary>Source corrections, branch scope and oligo provenance</summary>',
        info(M.CAVEAT), '<seq>', *oligo_rows(M.oligos()), '</seq>',
        '</details></main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
