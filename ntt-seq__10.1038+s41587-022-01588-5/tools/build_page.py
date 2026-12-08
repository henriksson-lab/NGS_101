#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import ntt_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_views import handoff_section

OUT = HERE.parent / "ntt-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    return "\n".join((
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Both mates read genomic DNA. Custom Index 2 first reads the '
        'eight-base MEDSA target barcode, then a 14-base adapter interval '
        'and the 16-base 10x cell barcode. Index 1 identifies the sample.</p>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              plan.read_uses, plan.acquired_roles),
        panel(duplex_rows(plan.library, label="representative NTT chromatin library"),
              cls="long", caption=M.FINAL_CAPTION),
        '<p>The table shows the reported 60-cycle mate recipe. The '
        'chromatin-only PBMC experiment used 50 cycles per mate. '
        'The surface-protein tag library is a separate branch.</p>',
        '<h2>From target-coded fragments to a cell-indexed library</h2>',
        '<p>Targeted transposition introduces the MEDSA identifier. '
        'A Chromium gel-bead copy supplies the cell barcode. '
        'Sample-index PCR completes the library.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("target_coded_fragments", "targeted_nuclei"),
            ("cell_barcoded", "post_tagment_pellet"),
            ("sequencing_library", "paired_index_copy"),
        )),
        '<details><summary>Oligo orders, custom primer sites and source scope</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   read_lengths=plan.read_lengths, show_read_content=False),
        info(plan.limitation), info(M.CAVEAT), handoff_section(graph),
        '</details></main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
