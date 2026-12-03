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
        info(M.SOURCE), info(M.SUMMARY), f'<div class="caveat">{M.SEQUENCE_BOUNDARY}</div>',
        '<h2>Prepare the specimen</h2>', info(M.PREPARATION_CAPTION),
        '<h2>Hybridize adjacent target-probe pairs</h2>',
        workflow_panel(M.target_hybridization(), cls="small"),
        info(M.TARGET_CAPTION),
        '<h2>Assemble the branched-DNA signal tree</h2>',
        tree_panel(M.MODEL, f"{M.TREE_MULTIPLICITY_SOURCE} The documented probe-pair range "
                   f"gives {lo:,}–{hi:,} theoretical label sites per target RNA."),
        '<h2>Detect the signal</h2>', info(M.DETECTION_CAPTION),
        info(M.READOUT),
        sp.read_spec_table([sp.read_spec("Sequencing output", None,
                           "No sequencing library or reads", "not_applicable")],
                           "Branched-DNA signal is measured by flow cytometry."),
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
