#!/usr/bin/env python3
"""Build the retained chemistry and sequencing view of the native SurePlex/VeriSeq PGS library."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import sureplex as M
import seqprimers as sp
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_views import assemble_page

OUT = HERE.parent / "sureplex.html"


def render() -> str:
    graph = M.protocol_graph()
    final = graph.materials["library"].state
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p><a href="{M.NOTES}">Research notes</a></p>',
        '<h2>From whole-genome amplification to the normalized single strand</h2>',
        '<p>The SurePlex guide supplies proprietary preamplification and whole-genome '
        'amplification stages. VeriSeq tagmentation and indexing add the library '
        'ends. Alkaline elution from the normalization beads yields the retained '
        'single-stranded DNA before pooling.</p>',
        '<p>The production PCR shows N701 as an example. The exact ordered '
        'stock strands, native adapter junctions and selected pair remain open.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("sample_wga", "sample_amp_mix"),
                        ("tagged", "chosen"),
                        ("amplified", "neutralized"),
                        ("normalized_ss", "norm_wash2_retained")),
        ),
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS, "The VeriSeq guidance note describes a "
                           "36-cycle single-read MiSeq recipe for single- or dual-index "
                           "libraries. The graph follows the dual-index preparation. "
                           "Exact index cycles and an executed run remain unassigned."),
        panel(final.rows(), cls="long",
              caption="Inferred normalized single-stranded library. Either orientation represents one possible isolated strand"),
        '</section>',
        '<details><summary>Commercial scope and unresolved strand assignments</summary>',
        info(M.CAVEAT), info(M.SOURCE_LIMITATION), '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
