#!/usr/bin/env python3
"""Build a sequencing-first view of the ligation-first MethylC-seq library."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import methylc_seq as M
import seqprimers as sp
from chemdraw import (duplex_rows, panel, protocol_graph_panels,
                      workflow_from_protocol_graph, workflow_panel)
from page import head, info
from protocol_views import assemble_page

OUT = HERE.parent / "methylc-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["methylc_library"]
    library = plan.library
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The compatible <strong>Read 1 and Read 2</strong> sites face into the bisulfite-treated '
        'insert. Unmodified C becomes U and is copied as T. 5mC and 5hmC read as C. '
        'The i7 site reads a sample index. The published preparation ends at quantification, '
        'so acquired reads and cycles are unassigned.</p>',
        panel(duplex_rows(library, label="compatible library model"), cls="long",
              caption="Representative single-index NEXTflex library with an unassigned genomic insert"),
        '<h2>From protected adapter ligation to the converted insert</h2>',
        '<p>End repair and dA tailing make a substrate for methylated NEXTflex '
        'adapters. Bisulfite transforms the genomic insert while protected '
        'adapter bases retain their coding identities. Uracil-tolerant PCR '
        'copies the converted template into the sequenceable library.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "amplified_library", stop_steps=frozenset({"fragment"}),
            omit_unchanged=frozenset({"end_repair_cleanup", "da_tail_cleanup", "ligation_cleanup_1",
                                      "ligation_cleanup_2", "preconversion_qc_allocate", "recover_converted"})),
            caption="From fragmented genomic DNA to the amplified converted library"),
        '<details><summary>Full library preparation and quantification</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Compatible read and index positions</summary>',
        sp.read_content_table(library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles,
                              acquisition_unspecified=plan.acquisition_unspecified), '</details>',
        '<details><summary>NEXTflex kit-family evidence and compatible primer sites</summary>',
        info(M.CAVEAT), info(plan.limitation),
        sp.section(library, plan.primers, show_read_content=False, acquisition_unspecified=True),
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
