#!/usr/bin/env python3
"""Build DBiT-seq from retained A-coordinate cDNA."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import dbit_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "dbit-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    terminal, = graph.sequencing
    plan = graph.sequencing[terminal]
    readout = sp.read_spec_table((
        sp.read_spec("Read 1", 100, "Transcript-derived mate used for alignment", "include"),
        sp.read_spec("Read 2", 100, "UMI and A/B spatial address; antibody/spatial barcode in the separate protein assay",
                     "extract"),
    ), "Reported 2020 HiSeq 4000 experiment. The compatible 2021 Table S2 primer "
       "scaffold does not assign that run to the depicted reference library.")
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        f'<div class="caveat">{M.CAVEAT}</div>',
        '<h2>Sequencing readout</h2>', readout,
        '<h2>Library preparation</h2>',
        '<p>The first view starts from single-stranded A-coordinate cDNA, before B ligation.</p>',
        protocol_graph_panels(graph, first_view=((terminal, "a_cdna"),)),
        '<details><summary>Full oligo orders and conditional primer placement</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        sp.section(plan.library, plan.primers, required_roles=(),
                   acquisition_unspecified=True, show_read_content=False, intro=M.SEQUENCING_INTRO),
        AnnotationSlot.AFTER_WORKFLOW, '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
