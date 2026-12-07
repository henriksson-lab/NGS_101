#!/usr/bin/env python3
"""Build branch-qualified scRICA-seq readout and workflow."""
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

OUT = HERE.parent / "scrica-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    references = []
    for heading, library, primers, caption, intro in M.FINAL_LIBRARIES:
        unpaired = tuple(s.name + "'" for s in library if s.is_role_token())
        references.extend((
            f'<h3>{heading}</h3>',
            panel(duplex_rows(library, label="library", unpaired=unpaired),
                  cls="long", caption=caption),
            sp.section(library, primers, intro=intro, required_roles=(),
                       acquisition_unspecified=True, show_read_content=False)
            if primers else info(intro),
        ))
    readouts = sp.read_spec_table(M.READ_SPECS["TSS long-fragment library"], M.READ_SPECS_NOTE)
    accessibility = graph.sequencing["atac_library"]
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        AnnotationSlot.INTRO,
        '<h2>Sequencing readout</h2>',
        '<h3>Low-throughput TSS and TES isoform libraries</h3>', readouts,
        '<p>In the inferred Read 2 layouts, TSS reads tag1, UMI and N6 in that order. '
        'TES reads N6, UMI and tag1. Both pools retain separate long and short fractions.</p>',
        '<h3>Low-throughput accessibility library</h3>', info(accessibility.limitation),
        '<h2>Library preparation</h2>', WorkflowSection('scRICA-seq library preparation'),
        '<details><summary>Endpoint, primer and oligo reference views</summary>',
        info(M.CAVEAT), *references, '<seq>', *oligo_rows(M.oligos()), '</seq>',
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
