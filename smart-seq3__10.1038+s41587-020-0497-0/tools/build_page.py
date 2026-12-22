#!/usr/bin/env python3
"""Build original SMART-seq3 readout and retained library route."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, assemble_page

OUT = HERE.parent / "smart-seq3.html"


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    parts = [
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        info(M.CAVEAT),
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
        '<details><summary>RT and preamplification oligo orders</summary><seq>',
        *oligo_rows(M.oligos()), '</seq></details>',
        '<details><summary>Preamplification calculations</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        info("The eight-base UMI on 5′ fragments supports molecule counting. Internal fragments "
             "supply transcript coverage. The published primary mouse fibroblast reconstruction used "
             "paired-end reads to link the 5′ UMI in Read 1 to transcript sequence in its mate. "
             "The diagrams place compatible primers for the standard Nextera option."),
        *(f'<h3>{heading}</h3>' + SequencingReadout(terminal, caption=M.FINAL_CAPTION).render_library(graph)
          for terminal, heading in (("sequencing_tso_class", "TSO-retaining 5′ fragment"),
                                    ("sequencing_internal_class", "Internal fragment"))),
        '</section></div>',
    ]
    return assemble_page(graph, parts)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
