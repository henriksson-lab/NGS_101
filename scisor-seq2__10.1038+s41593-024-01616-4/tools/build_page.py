#!/usr/bin/env python3
"""Build ScISOr-seq2 workflow and source-qualified long-read outputs."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from page import head, info
from protocol_views import WorkflowSection, assemble_page, sequencing_limitation

OUT = HERE.parent / "scisor-seq2.html"


def render() -> str:
    graph = M.protocol_graph()
    pacbio = graph.sequencing["pacbio_library"]
    ont = graph.sequencing["ont_loaded_library"]
    rows = (
        sp.ReadContent(pacbio.acquired_roles[0], "variable",
                       "PacBio cDNA observations used for circular consensus", sp.READ_USES["include"]),
        sp.ReadContent(ont.acquired_roles[0], "variable",
                       "PromethION basecalled cDNA strand", sp.READ_USES["include"]),
    )
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        f'<div class="caveat">{M.CAVEAT}</div>',
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table(rows, "PacBio and Nanopore libraries come from separate preparations."),
        sequencing_limitation(pacbio), sequencing_limitation(ont),
        '<h2>Library preparation</h2>', WorkflowSection('ScISOr-seq2 library preparation'),
        '<details><summary>Primer orders and platform kit scope</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>', info(M.LIMIT),
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
