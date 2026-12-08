#!/usr/bin/env python3
"""Build original SMART-seq3 readout and retained library route."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "smart-seq3.html"


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    parts = [
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS, M.READ_SPECS_NOTE),
        info("The original library contains both tag-bearing 5′ fragments and internal "
             "fragments. The eight-base UMI on the 5′ class supports molecule counting. "
             "Internal fragments contribute transcript coverage."),
    ]
    for terminal, heading in (("sequencing_tso_class", "TSO-retaining 5′ fragment"),
                              ("sequencing_internal_class", "Internal fragment")):
        library = graph.sequencing[terminal].library
        unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
        parts.extend((f'<h3>{heading}</h3>',
                      panel(duplex_rows(library, label=heading, unpaired=unpaired),
                            caption="Regional Illumina-compatible library; native outer arms and exact primer sites remain open")))
    parts.extend((
        '<h2>From the template-switch UMI to the common indexed library</h2>',
        info("Template switching supplies the 5′ tag and the eight-base UMI. Amplified "
             "cDNA is fragmented by Tn5, so only terminal fragments preserve that tag. "
             "Both classes receive library indexes and remain in the common pool."),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("switched", "rna"),
            ("amplified", "heated_cdna"),
            ("tagged", "tagmentation_aliquot"),
            ("indexed", "released"),
            ("pooled_indexed_library", "indexed"),
        )),
        '<details><summary>Original RT and preamplification oligo orders</summary><seq>',
        *oligo_rows(M.oligos()), '</seq>', info(M.CAVEAT), '</details>',
        '<details><summary>Preamplification and conditional indexing primer contacts</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '</details></div>',
    ))
    return assemble_page(graph, parts)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
