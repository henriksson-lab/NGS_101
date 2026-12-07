#!/usr/bin/env python3
"""Build original Slide-seq readout and Sequence2 library workflow."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page

OUT = HERE.parent / "slide-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    library = M.FINAL_LIBRARY
    unpaired = tuple(s.name + "'" for s in library if s.is_role_token())
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        AnnotationSlot.INTRO, f'<div class="caveat">{M.CAVEAT}</div>',
        '<h2>Sequencing readout</h2>', sp.read_spec_table(M.READ_SPECS, M.SEQUENCING_ENDING),
        '<h2>Library preparation</h2>', WorkflowSection('Slide-seq library preparation'),
        '<details><summary>Oligo orders and supporting molecular views</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '<seq>', *oligo_rows(M.oligos()), '</seq>',
        panel(duplex_rows(library, label="library", unpaired=unpaired),
              cls="long", caption=M.FINAL_CAPTION),
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
