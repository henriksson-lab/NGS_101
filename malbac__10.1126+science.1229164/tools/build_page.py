#!/usr/bin/env python3
"""Build the original human MALBAC amplification schematic."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import malbac as M
import seqprimers as sp
from chemdraw import oligo, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "malbac.html"
TITLE = "MALBAC — quasi-linear single-cell whole-genome amplification"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["library"]
    amplified = graph.materials["amplified_genome"]
    oligos = "\n".join([
        oligo("Representative MALBAC random primer", M.random_primer().segments),
        oligo("Representative MALBAC PCR primer", M.pcr_primer().segments),
    ])
    return assemble_page(graph, (
        head(TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{TITLE}</h1>',
        '<p class="research-notes"><a href="01_malbac.html">Research notes</a></p>',
        info('Defining source: <a href="https://doi.org/10.1126/science.1229164">'
             'Zong et al., Science 2012</a>.'),
        '<p>The study used MALBAC to amplify genomic DNA from individual human SW480 cells.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table([
            sp.read_spec("Sequencing output", None, "Amplified genomic DNA for whole-genome sequencing",
                         "include"),
        ], plan.limitation),
        panel(amplified.state.rows(), cls="long",
              caption="Representative PCR product before library preparation. "
                      "Which ends enter the sequenced fragment remains unassigned."),
        '<h2>How looping limits reuse of a full amplicon</h2>',
        '<p>A random primer adds the common handle to a first copy. Copying that '
        'strand creates opposite complementary handles. Their pairing loops the '
        'full amplicon during preamplification. The handle serves as the PCR '
        'priming site after the loop opens.</p>',
        '<p>Figure 1 gives a 27-base common handle and eight degenerate bases. '
        'The displayed handle remains inferred from a related primer example.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True, first_view=(
            ("semi_amplicon", "genome"),
            ("full_amplicon", "released_semi_amplicon"),
            ("looped_amplicon", "full_amplicon"),
            ("amplified_genome", "looped_amplicon"),
        )),
        '<details><summary>Candidate primer orders, first-copy geometry and source limits</summary>',
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW, AnnotationSlot.AFTER_WORKFLOW,
        '<seq>', oligos, '</seq>',
        '<p>The inventors’ <a href="https://patents.google.com/patent/US20140200146A1/en">'
        'MALBAC patent, Example II</a>, and the later '
        '<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC4566271/">Daphnia study</a> '
        'give the candidate common handle. The worked patent primers use five random '
        'bases followed by GGG or TTT. The native experiment’s exact primer, '
        'downstream library preparation, and sequencing run settings still require '
        'the original supplement.</p>',
        '</details></div>',
    ), collapse_detail_views=True)


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
