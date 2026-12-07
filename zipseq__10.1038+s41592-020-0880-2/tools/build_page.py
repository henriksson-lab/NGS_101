#!/usr/bin/env python3
"""Build ZipSeq host gene-expression and zipcode readouts."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import zipseq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page

OUT = HERE.parent / "zipseq.html"


def render() -> str:
    graph = M.protocol_graph()
    readouts = []
    references = []
    for heading, library, _, caption, _ in M.FINAL_LIBRARIES:
        unpaired = tuple(s.name + "'" for s in library if s.is_role_token())
        readouts.extend((
            f'<h3>{heading}</h3>',
            sp.read_spec_table(M.READ_SPECS[heading],
                               "Cycles are the Chromium v3 guide recommendation. "
                               "The study reports using kit-recommended settings."),
        ))
        references.extend((
            f'<h3>{heading}</h3>',
            panel(duplex_rows(library, label="library", unpaired=unpaired),
                  cls="long", caption=caption),
        ))
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        AnnotationSlot.INTRO,
        '<h2>Sequencing readout</h2>', *readouts, info(M.LIMIT),
        '<p>The page follows the tumor experiment’s Chromium v3 route. The exact '
        'experimental guide revision and NPOM-modified base positions remain unresolved.</p>',
        '<h2>Library preparation</h2>', WorkflowSection('ZipSeq library preparation'),
        '<details><summary>Source scope, oligo orders and supporting diagrams</summary>',
        info(M.CAVEAT), AnnotationSlot.AFTER_WORKFLOW, *references,
        '<seq>', *oligo_rows(M.oligos()), '</seq>', '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
