#!/usr/bin/env python3
"""Build DR-seq native genome and transcriptome readout views."""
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

OUT = HERE.parent / "dr-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    readouts = []
    references = []
    for material_id, (heading, _, _, caption, intro) in zip(
        ("dna_library", "rna_library"), M.FINAL_LIBRARIES, strict=True,
    ):
        plan = graph.sequencing[material_id]
        library = plan.library
        unpaired = tuple(s.name + "'" for s in library if s.is_role_token())
        readouts.extend((
            f'<h3>{heading}</h3>',
            sp.read_spec_table(M.READ_SPECS[heading], plan.limitation),
        ))
        references.extend((
            f'<h3>{heading}</h3>',
            panel(duplex_rows(library, label="library", unpaired=unpaired),
                  cls="long", caption=caption),
            info(intro),
        ))
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        f'<div class="caveat">{M.CAVEAT}</div>', AnnotationSlot.INTRO,
        '<p>The published P3 and P2 orders differ. The model retains both as printed.</p>',
        '<h2>Sequencing readout</h2>', *readouts,
        '<h2>Library preparation</h2>', WorkflowSection('DR-seq library preparation'),
        '<details><summary>Full oligo orders and supporting molecular views</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        AnnotationSlot.AFTER_WORKFLOW, *references, '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
