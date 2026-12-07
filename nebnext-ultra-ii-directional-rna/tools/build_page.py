#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import directional_rna as M
import seqprimers as sp
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import PrimerBindingSection, assemble_page

OUT = HERE.parent / "nebnext-ultra-ii-directional-rna.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["library"]
    i7 = next(primer for primer in plan.primers if primer.role == "Index 1 (i7)")
    landing = sp.locate(plan.library, i7, n=len(M.INDEX_1_IN_PRIMER))
    if landing is None:
        raise ValueError("The compatible i7 primer must land on the retained E7335 example")
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        AnnotationSlot.INTRO,
        '<h2>Sequencing readout</h2>', info(plan.limitation),
        info(f"The compatible Index 1 starts at the copied i7 window <code>{landing.reads}</code>. "
             "The mate primers face opposite ends of the modeled cDNA insert."),
        sp.read_content_table(plan.library, plan.primers,
                              acquisition_unspecified=plan.acquisition_unspecified),
        AnnotationSlot.SEQUENCING, f'<div class="caveat">{M.CAVEAT}</div>',
        AnnotationSlot.BEFORE_WORKFLOW, '<h2>Library preparation</h2>',
        protocol_graph_panels(graph, first_view=(("pcr_eluate", "second"),)),
        '<details><summary>Primer placement and supporting molecular views</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        PrimerBindingSection("library", "Compatible primer placement", "Sequencing primers",
                             show_read_content=False),
        '</details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
