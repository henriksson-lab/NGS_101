#!/usr/bin/env python3
"""Build the superRCA assay schematic."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import superrca as M
import seqprimers as sp
from chemdraw import panel, workflow_panel
from page import head, info

OUT = HERE.parent / "superrca.html"


def render() -> str:
    return "\n".join([
        head(M.TITLE), '<div class="wrap">',
        f'<h1>{M.TITLE}</h1>',
        '<p class="research-notes"><a href="01_superrca.html">Research notes</a></p>',
        info(M.SOURCE),
        '<section><h2 id="assay-readout">Flow cytometry readout</h2>',
        '<p>The flow cytometer counts fluorescent superRCA objects. Each reporter '
        'is built around repeats of one starting target circle. Probes on the '
        'secondary repeats report the allele class.</p>',
        panel(M.cluster(labelled=True).rows(), cls="long",
              caption="Representative fluorescent object. Secondary allele-specific "
                      "repeats stay associated with the primary target concatemer."),
        '</section>',
        '<details><summary>Readout classification</summary>',
        sp.read_spec_table([
            sp.read_spec("Sequencing output", None, "None", "not_applicable")
        ], "The measured output is allele-class fluorescence."),
        '</details>',
        '<h2>Link an allele to a fluorescent object</h2>', workflow_panel(M.workflow(compact=True), cls="long"),
        '<details><summary>Representative IDH2 sequence and source scope</summary>',
        info(f'The displayed local IDH2 R140Q interval comes from '
             f'<a href="{M.IDH2_REFERENCE}">published IDH2 chromatograms</a>. '
             'The superRCA study tested this allele. The paper also reports microscopy '
             'and independent NGS and ddPCR comparisons.'),
        '</details>',
        '<details open><summary>Published discrepancy: promised oligo table</summary>',
        info('The published peer-review file (MOESM3, reply to reviewer point 12) says '
             'the PCR primers, ligation template, padlock probes, RCA primers and '
             'fluorescent probes were added as Supplementary Table S2. The published '
             'Supplementary Information (MOESM1) contains only Supplementary Table 1, '
             'a method comparison, and the source-data workbook holds figure data. '
             'The schematic therefore draws these oligos as roles without bases. '
             'The full amplicon and the strand that is circularized stay open until '
             'that table or another author source is available.'),
        '</details>',
        '<details><summary>Full workflow and retained reaction mixture</summary>',
        workflow_panel(M.workflow(), cls="long"), '</details>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
