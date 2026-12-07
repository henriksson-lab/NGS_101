#!/usr/bin/env python3
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import fs_pcrfree as M
import seqprimers as sp
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations

OUT=HERE.parent/"nebnext-ultra-ii-fs-dna-pcr-free.html"


def render() -> str:
    graph = M.protocol_graph()
    state = graph.materials["library"].state
    reads = (sp.read_spec("Sequencing output", "run-dependent",
                          "Genomic insert with dual-index and UMI regions in the library",
                          "undetermined"),)
    return "\n".join((
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        info(M.SOURCE),
        '<p>A PCR-free route retains the forked ends of the full-length UDI–UMI adapters.</p>',
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table(reads, "The preparation defines an Illumina-compatible library. "
                           "Run roles, cycles, and exact primer landing remain unassigned."),
        panel(state.rows(), cls="long", caption=(
            "INFERRED — recovered library with the local ligation contacts and read-through intervals. "
            "Exact adapter stems and identifier positions remain unassigned.")),
        '<details><summary>Later adapter-guide sequencing settings</summary>',
        info(M.SOURCE_LIMITATION), '</details>',
        '<h2>How the library is made</h2>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("size_select_retained", "dna"),)),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
