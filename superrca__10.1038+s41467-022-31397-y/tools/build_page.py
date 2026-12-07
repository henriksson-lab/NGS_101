#!/usr/bin/env python3
"""Build the superRCA assay schematic."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import superrca as M
import seqprimers as sp
from chemdraw import workflow_panel
from page import head, info

OUT = HERE.parent / "superrca.html"


def render() -> str:
    return "\n".join([
        head(M.TITLE), '<div class="wrap">',
        f'<h1>{M.TITLE}</h1>',
        '<p class="research-notes"><a href="01_superrca.html">Research notes</a></p>',
        info(M.SOURCE),
        '<h2>Flow cytometry readout</h2>',
        '<p>A flow cytometer counts labeled superRCA objects. Probe fluorescence distinguishes '
        'the mutant and wild-type allele classes. The paper also shows fluorescence microscopy '
        'and compares independent NGS and ddPCR measurements.</p>',
        info(f'INFERRED — the displayed IDH2 R140Q interval is a representative local reference '
             f'from <a href="{M.IDH2_REFERENCE}">published IDH2 chromatograms</a>. '
             'The superRCA report tested this allele. The full amplicon, retained circle strand '
             'and assay oligo sequences remain unresolved. The peer-review response cites '
             'Supplementary Table S2.'),
        '<details><summary>Readout classification</summary>',
        sp.read_spec_table([
            sp.read_spec("Sequencing output", None, "None", "not_applicable")
        ], "The measured output is allele-class fluorescence."),
        '</details>',
        '<h2>Link an allele to a fluorescent object</h2>', workflow_panel(M.workflow(compact=True), cls="long"),
        '<details><summary>Full workflow and retained reaction mixture</summary>',
        workflow_panel(M.workflow(), cls="long"), '</details>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
