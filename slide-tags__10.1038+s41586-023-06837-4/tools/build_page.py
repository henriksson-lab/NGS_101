#!/usr/bin/env python3
"""Build branch-qualified Slide-tags sequencing and molecular views."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import slide_tags as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel
from page import head, info
from protocol_views import WorkflowSection, assemble_page

OUT = HERE.parent / "slide-tags.html"


def render() -> str:
    graph = M.protocol_graph()
    branch_views = []
    for heading, library, primers, caption, intro in M.FINAL_LIBRARIES:
        unpaired = tuple(s.name + "'" for s in library if s.is_role_token())
        branch_views.extend((
            f'<h3>{heading}</h3>',
            panel(duplex_rows(library, label="library", unpaired=unpaired),
                  cls="long", caption=caption),
            sp.section(library, primers, intro=intro, required_roles=(),
                       acquisition_unspecified=True, show_read_content=False)
            if primers else info(intro),
        ))
    caveat, discrepancy = M.CAVEAT.split("<b>Published discrepancy:</b>", 1)
    readout = sp.read_spec_table((
        sp.read_spec("Sequencing output", "unassigned",
                     "Gene expression: nuclear cDNA with droplet barcode and UMI", "include"),
        sp.read_spec("Sequencing output", "unassigned",
                     "TAGS cell-barcode FASTQ: 16-base cell barcode and 12-base feature UMI",
                     "extract"),
        sp.read_spec("Read 2", "unassigned",
                     "TAGS spatial library, inferred guide-based layout: puck code at bases 1–8 and 27–32",
                     "extract"),
        sp.read_spec("Read 1", "unassigned", "Multiome ATAC guide: genomic fragment from the Read 1N end",
                     "include"),
        sp.read_spec("Read 2", "unassigned", "Multiome ATAC guide: genomic fragment from the Read 2N end",
                     "include"),
        sp.read_spec("Sequencing output", "unassigned",
                     "SLAC and Multiome spatial libraries: native read placement unassigned",
                     "undetermined"),
    ), M.RNA_TAG_RUN_SCOPE)
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<div class="caveat"><b>Published discrepancy.</b>' + discrepancy + '</div>',
        '<h2>Sequencing readout</h2>', readout, info(M.ATAC_RUN_SCOPE),
        '<h2>Library preparation</h2>', WorkflowSection('Slide-tags library preparation'),
        '<details><summary>Branch endpoints and read-placement evidence</summary>',
        info(caveat), *branch_views, '</details>',
        '<details><summary>Key oligo orders</summary><seq>',
        *oligo_rows(M.oligos()), '</seq></details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
