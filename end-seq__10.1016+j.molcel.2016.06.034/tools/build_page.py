#!/usr/bin/env python3
"""Build the END-seq page for endogenous genomic DNA ends."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import end_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_views import handoff_section

OUT = HERE.parent / "end-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["library"]
    return "\n".join((
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<p>END-seq maps the locations and strands of processed genomic '
        'double-strand-break ends.</p>',
        '<section id="sequencing-readout"><h2>Sequencing readout</h2>',
        '<p>The first aligned Read 1 base marks the processed break boundary. '
        'The original overhang is lost during blunting. Published runs were '
        '50-base HiSeq 2500 or 75-base NextSeq 500 single-end. The exact '
        'loaded sequencing reagent and index cycles remain unassigned.</p>',
        sp.read_spec_table(M.READ_SPECS, sp.PARTIAL_GEOMETRY_NOTE),
        sp.diagram(plan.library, plan.primers,
                   'INFERRED — source-retained USER arms flank the processed '
                   'break-to-shearing interval. The arrow shows the compatible '
                   'Read 1 contact at the break-side arm. PCR-added outer ends '
                   'and sample-index architecture remain unassigned.'),
        '</section>',
        '<h2>Retained molecular route</h2>',
        '<p>End repair makes a ligation-ready break end. The first, biotinylated '
        'hairpin marks that end before genomic DNA is sheared. Affinity capture '
        'retains the marked interval, then the second hairpin attaches at its '
        'sheared end. USER opens the hairpins before indexing PCR.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("tagged", "clean"),
                                          ("captured", "recovered"),
                                          ("double_hairpin", "captured"),
                                          ("library", "double_hairpin"))),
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
