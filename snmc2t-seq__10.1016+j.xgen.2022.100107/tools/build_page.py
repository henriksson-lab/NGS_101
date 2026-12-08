#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import snmc2t_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import Scene, panel, protocol_graph_panels
from page import head, info
from protocol_views import handoff_section, sequencing_limitation

OUT = HERE.parent / "snmc2t-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    final = Scene()
    final.strand("library order", plan.library.segments,
                 label="representative indexed-end and insert order for either class")
    return "\n".join((
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<p>Genomic DNA and transcript-derived DNA from the same nucleus are '
        'sequenced in a shared bisulfite library.</p>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        info(M.SEQUENCING_INTRO),
        sp.read_spec_table(M.READ_SPECS, M.READ_SPECS_NOTE),
        panel(final.rows(), cls="long", caption=M.FINAL_CAPTION),
        sequencing_limitation(plan),
        '<h2>How RNA-derived and genomic DNA reach the same library</h2>',
        '<p>Reverse transcription and amplification with methylated dCTP provide '
        'a protected copy of the RNA for bisulfite treatment. The same conversion '
        'reports genomic methylation as base sequence. Random priming adds the '
        'inline cell-barcode region to copies of both classes.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("switched", "nucleus"), ("amplified", "heat_treated_rt"),
            ("converted", "treated"), ("primed", "denatured"),
            ("adapted", "ss_copies"), ("library_amp", "adapted"),
        )),
        '<details><summary>Oligo orders, nuclear finish and whole-cell variant</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        info(M.CAVEAT), handoff_section(graph),
        '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
