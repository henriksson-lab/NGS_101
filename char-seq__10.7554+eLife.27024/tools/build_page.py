#!/usr/bin/env python3
"""Build the endogenous fly ChAR-seq library page."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import (protocol_graph_panels,
                      workflow_from_protocol_graph, workflow_panel)
from page import head, info
from protocol_views import SequencingReadout, SourceRead, assemble_page

OUT = HERE.parent / "char-seq.html"
METRICS = "https://cdn.elifesciences.org/articles/27024/elife-27024-supp1-v2.xlsx"


def render() -> str:
    graph = M.protocol_graph()
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2>From a captured contact to the selected library</h2>',
        '<p>The opened bridge joins one chromatin-associated RNA to nearby genomic DNA. '
        'After second-strand synthesis and crosslink reversal, the original lower bridge strand '
        'still carries the affinity tag. Shearing and selection recover the tagged junction. '
        'Library finishing retains the junction with its RNA-derived and genomic flanks.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "polished_eluate", stop_steps=frozenset({"capture"}),
            omit_unchanged=frozenset({"wash_user_opened", "recover_pcr1_supernatant",
                                      "first_ampure_cleanup", "split_pcr1_eluate"})),
            caption="From affinity-captured contacts to the selected library"),
        '<details><summary>Full contact preparation and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Read settings and RNase control</summary>',
        sp.read_spec_table(M.READ_SPECS, M.READ_SPECS_NOTE),
        '<p>The contact libraries used MiSeq and NextSeq. '
        f'The separate RNase control used paired 75-base reads in <a href="{METRICS}">'
        'Supplementary file 1</a>.</p>', '</details>',
        '<details><summary>2018 bridge strands and the later UMI-bearing design</summary>',
        info(M.CAVEAT), '<seq>', *oligo_rows(M.oligos()), '</seq>',
        '</details>',
        SequencingReadout(
            "submitted_library", caption=M.FINAL_CAPTION,
            note="Read 1 crosses the bridge between RNA-derived cDNA and nearby genomic DNA "
                 "when it reaches the other flank. The study selected single reads with both flanks.",
            reads=(SourceRead("Read 1", 152, "RNA-derived cDNA, bridge and nearby genomic DNA",
                              "include"),),
        ),
        '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
