#!/usr/bin/env python3
"""Build the END-seq page for endogenous genomic DNA ends."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import end_seq as M
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_views import SequencingReadout, SourceRead, handoff_section

OUT = HERE.parent / "end-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    return "\n".join((
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<p>END-seq maps the locations and strands of processed genomic '
        'double-strand-break ends.</p>',
        '<h2>Retained molecular route</h2>',
        '<p>End repair makes a ligation-ready break end. The first, biotinylated '
        'hairpin marks that end before genomic DNA is sheared. Affinity capture '
        'retains the marked interval, then the second hairpin attaches at its '
        'sheared end. USER opens the hairpins before indexing PCR. '
        f'<a href="{M.SOURCE_FIGURE}">Original Fig. 1A</a>.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("tagged", "clean"),
                                          ("captured", "recovered"),
                                          ("double_hairpin", "captured"),
                                          ("library", "double_hairpin"))),
        SequencingReadout(
            "library", caption=M.FINAL_CAPTION, note=M.CAVEAT,
            reads=(SourceRead("Read 1", "50 (HiSeq 2500) or 75 (NextSeq 500)",
                              "The first aligned base marks the processed break boundary. "
                              "Alignment assigns the genomic strand.", "include"),),
        ).render(graph),
        '<details><summary>Hairpin topology, oligo orders and analysis boundary</summary>',
        M.A1_TOPOLOGY.folded_panel(
            "Adaptor 1 base by base: a 31-bp stem, an eight-base U-bearing loop and "
            "one terminal 3′ T ligation overhang. The two biotin-dT positions lie "
            "in the loop and appear as their underlying T bases."),
        M.A2_TOPOLOGY.folded_panel(
            "Adaptor 2 base by base: a 19-bp stem, a loop of eight dU bases followed by A and one "
            "terminal 3′ T ligation overhang."),
        '<h3>Oligo orders</h3><seq>', *oligo_rows(M.oligos()), '</seq>',
        info(M.SEQUENCING_INTRO), handoff_section(graph),
        '</details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
