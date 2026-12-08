#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import snmc_seq2 as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_views import handoff_section, sequencing_limitation

OUT = HERE.parent / "snmc-seq2.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    library = plan.library
    unpaired = tuple(s.name + "'" for s in library if s.is_role_token())
    return "\n".join((
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Forward and reverse reads come from copies of bisulfite-treated DNA. '
        'Conversion information appears as sequence differences after copying. '
        'The inline RP-H barcode and the two 10-base index codes jointly '
        'identify the nucleus. The displayed AD002 barcode and index pair 1 '
        'are printed representatives with unassigned run-cycle positions.</p>',
        sp.read_spec_table(M.READ_SPECS),
        panel(duplex_rows(library, label="representative indexed library", unpaired=unpaired),
              cls="long", caption=M.FINAL_CAPTION),
        sequencing_limitation(plan),
        '<h2>From one nucleus to the indexed methylome library</h2>',
        '<p>Bisulfite treatment creates uracil at converted sites. The RP-H '
        'primer creates a copy and adds the inline cell barcode before pooling. '
        'Adaptase supplies the opposite end for the indexing PCR.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("converted", "released"), ("primed", "annealed"),
            ("adapted", "denatured"), ("amplified", "adapted"),
        )),
        '<details><summary>Oligo orders, representative indexes and Adaptase limits</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        info(M.CAVEAT), handoff_section(graph),
        '</details></main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
