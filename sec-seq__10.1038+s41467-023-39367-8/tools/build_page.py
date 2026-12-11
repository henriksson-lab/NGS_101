#!/usr/bin/env python3
"""Build SEC-seq from the retained GEM reporter preparations."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import sec_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import (duplex_rows, panel, protocol_graph_panels,
                      workflow_from_protocol_graph, workflow_panel)
from page import head, info
from protocol_views import assemble_page

OUT = HERE.parent / "sec-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    readouts = []
    references = []
    for heading, library, _, caption, intro in M.FINAL_LIBRARIES:
        plan, = (plan for plan in graph.sequencing.values() if plan.library == library)
        readouts.extend((
            f'<h3>{heading}</h3>',
            info(intro),
            sp.read_content_table(library, plan.primers, plan.read_lengths, plan.read_uses,
                                  plan.acquired_roles),
            panel(duplex_rows(plan.library, label="library",
                              unpaired=tuple(segment.name + "'" for segment in plan.library
                                             if segment.is_role_token())),
                  caption=caption),
        ))
        references.append(sp.section(
            library, plan.primers, heading=heading, required_roles=plan.required_roles,
            show_read_content=False))
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>In the native human ASC experiment, both libraries use the 28/10/10/90 '
        'cycle recipe. Read 1 supplies a shared cell barcode and a molecule-specific UMI. '
        'Read 2 identifies either the transcript or the separate reporter for secreted IgG.</p>',
        *readouts,
        '<p>The GEX drawing uses the CG000317 Rev E P5 prefix. Another 10x guide '
        'prints a shorter prefix for the same index plate. The historical prefix '
        'and exact index pair for this study remain unassigned.</p>',
        '<h2>How the transcript and secretion tag acquire cell identity</h2>',
        '<p>PE anti-IgG marks IgG retained on a nanovial, and the B0911 anti-PE antibody '
        'supplies the DNA reporter. During GEM processing, transcript RT and separate '
        'feature-tag copying assign cell barcodes and UMIs. Library PCR adds sample indexes.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "rna_library", stop_steps={"capture"},
            omit_unchanged={"recover_gex_ligation"}),
            caption="Nanovial preparation and gene-expression library"),
        '<details><summary>Secretion-tag library from the separate reporter branch</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "sec_library", stop_steps={"split"}),
                       caption="Reporter branch through tag copying and library PCR"),
        '</details>',
        '<details><summary>Full preparation and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Full oligo orders, primer placement and vendor evidence</summary>',
        f'<div class="caveat">{M.CAVEAT}</div>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>', *references, '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
