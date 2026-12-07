#!/usr/bin/env python3
"""Build the MALBAC amplification schematic."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import malbac as M
import seqprimers as sp
from chemdraw import oligo, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations

OUT = HERE.parent / "malbac.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing['library']
    oligos = "\n".join([
        oligo("MALBAC random primer", M.random_primer().segments),
        oligo("MALBAC PCR primer", M.pcr_primer().segments),
    ])
    return "\n".join([
        head("MALBAC library chemistry"),
        '<div class="wrap" data-protocol-complete="true">',
        '<h1>MALBAC &mdash; quasi-linear single-cell whole-genome amplification</h1>',
        info('Defining source: <a href="https://doi.org/10.1126/science.1229164">'
             'Zong et al., Science 2012</a>.'),
        '<h2>Sequencing readout</h2>',
        sp.unresolved_read_content_table(
            plan.library, plan.limitation, declared_only=True),
        info('The displayed route ends at amplified DNA from a human single cell. '
             'The original supplementary methods remain to be checked for the handoff '
             'to library preparation and the instrument run layout.'),
        info('<b>Primer evidence.</b> Figure 1 describes a 27-nt common handle followed '
             'by eight variable bases. Example II of the MALBAC patent uses five random '
             'bases followed by GGG or TTT in its worked primers. The common handle '
             'shown here is an inferred candidate in the Science paper’s 27 + 8 architecture.'),
        '<h2>How MALBAC amplifies genomic DNA</h2>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("amplified_genome", "genome"),)),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '<details><summary>Primer evidence and orders</summary><seq>', oligos, '</seq>',
        info('The inventors’ <a href="https://patents.google.com/patent/US20140200146A1/en">'
             'MALBAC patent, Example II</a>, and the later '
             '<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC4566271/">Daphnia study</a> '
             'give the candidate common handle. N marks the random foot and X the '
             'schematic genomic interval.'),
        '</details>',
        '</div>',
    ])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
