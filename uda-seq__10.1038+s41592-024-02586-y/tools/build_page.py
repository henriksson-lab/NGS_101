#!/usr/bin/env python3
"""Build the UDA-seq reaction workflow and branch-specific readouts."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "uda-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    readouts = []
    references = []
    for heading, library, _, caption, _ in chem.FINAL_LIBRARIES:
        unpaired = tuple(s.name + "'" for s in library if s.is_role_token())
        readouts.extend((f"<h3>{heading}</h3>", sp.read_spec_table(chem.READ_SPECS[heading])))
        references.extend((f"<h3>{heading}</h3>",
                           panel(duplex_rows(library, label="library", unpaired=unpaired),
                                 cls="long", caption=caption)))
    return assemble_page(graph, (
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE), info(chem.SUMMARY),
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        f'<div class="caveat">{chem.CAVEAT}</div>', AnnotationSlot.INTRO,
        '<h2>Sequencing readout</h2>', info(chem.SEQ_LIMIT), *readouts,
        AnnotationSlot.SEQUENCING, AnnotationSlot.BEFORE_WORKFLOW,
        '<h2>Library preparation</h2>',
        protocol_graph_panels(graph, collapse_precursors=True),
        '<details><summary>Bead oligo and supporting molecular diagrams</summary>',
        AnnotationSlot.AFTER_WORKFLOW, *references, '</details>',
        '<details><summary>Key oligo orders</summary><seq>',
        *oligo_rows(chem.oligos()), '</seq></details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
