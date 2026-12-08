#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import primeflow as M
from branched_dna import tree_panel
from chemdraw import workflow_panel
from page import head, info
import seqprimers as sp

OUT = HERE.parent / "primeflow-rna.html"


def render() -> str:
    lo, hi = M.MODEL.labels_per_target
    return "\n".join([
        head(M.TITLE), '<div class="wrap">', f'<h1>{M.TITLE}</h1>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        info(M.SOURCE),
        '<h2 id="assay-readout">Flow cytometry readout</h2>',
        '<p>Fluorescence in each cell reports RNA detected by a gene-specific probe set. '
        'Antibody channels can identify the cell population carrying the RNA signal. '
        'The 2022 guide lists Alexa Fluor 647, 488, 750 and 568 as probe dyes.</p>',
        tree_panel(M.MODEL, "A docked preamplifier recruits amplifiers and fluorescent "
                   "label probes. Each tree amplifies the signal at the bound RNA."),
        '<h2>How adjacent probes create a signal</h2>',
        '<p>Adjacent probe pairs provide the preamplifier docking site. '
        'The published table labels two rows human IL-2 and gives accession NM_021803. '
        'Both printed sequences pair to adjacent regions of '
        '<a href="https://www.ncbi.nlm.nih.gov/nuccore/NM_021803.4">IL21 RefSeq NM_021803.4</a>. '
        'The drawing uses the matched IL21 target and leaves the complete probe tails open.</p>',
        workflow_panel(M.target_hybridization(), cls="small"),
        '<details><summary>Specimen preparation, hybridization and detection conditions</summary>',
        info(M.PREPARATION_CAPTION), info(M.TARGET_CAPTION), info(M.DETECTION_CAPTION),
        '</details>',
        '<details><summary>Sequence scope and signal-tree model</summary>',
        info(M.SEQUENCE_BOUNDARY),
        info(f"{M.TREE_MULTIPLICITY_SOURCE} The source probe-pair range gives "
             f"{lo:,}–{hi:,} theoretical label sites per target RNA."),
        '</details>',
        '<details><summary>Assay classification</summary>',
        sp.read_spec_table([sp.read_spec("Sequencing output", "not applicable",
                           "Per-cell fluorescence measured by flow cytometry", "not_applicable")],
                           "Adjacent probes recruit a branched-DNA signal tree at the RNA target."),
        '</details>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
