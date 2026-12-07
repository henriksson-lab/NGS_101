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
        info(M.SOURCE), info(M.SUMMARY),
        '<h2>Flow cytometry readout</h2>',
        '<p>Measure RNA-target fluorescence in each cell. The 2022 guide assigns four dyes '
        'to four probe types. Antibody staining can identify the cell population carrying '
        'the RNA signal.</p>',
        '<h2>How adjacent probes create a signal</h2>',
        '<p>Two neighboring probes on human IL-2 RNA provide the docking site for the '
        'preamplifier. Their binding arms are inferred from the source target sequence. '
        'The tail and tree oligos remain unresolved.</p>',
        workflow_panel(M.target_hybridization(), cls="small"),
        tree_panel(M.MODEL, "Each docked preamplifier recruits amplifier strands, "
                   "which in turn bind fluorescent label probes."),
        '<p><strong>Source discrepancy.</strong> Page 5 of the 2022 guide describes three '
        'amplification structures. Page 9 lists four probe types, one per dye. The number '
        'of distinct physical tree structures remains unassigned.</p>',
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
