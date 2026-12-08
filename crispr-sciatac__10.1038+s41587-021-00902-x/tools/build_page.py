#!/usr/bin/env python3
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
from protocol_views import render_annotations, sequencing_limitation

OUT = HERE.parent / "crispr-sciatac.html"

READOUTS = (
    ("atac_library", "Read 1 and Read 2 sequence 45 bases from opposite ends of an "
     "accessible genomic fragment. The 43-cycle Index 1 passes through fixed bases and "
     "recovers BC1 and BC3. The eight-cycle Index 2 recovers BC2."),
    ("guide_library", "A single 162-base Read 1 recovers the guide spacer and the "
     "same three cell barcodes on one molecule. Their combination links this read "
     "to the accessibility profile."),
)


def render() -> str:
    graph = M.protocol_graph()
    readouts = []
    read_tables = []
    for (heading, _, _, caption, intro), (output, summary) in zip(M.FINAL_LIBRARIES, READOUTS, strict=True):
        plan = graph.sequencing[output]
        readouts.extend((f'<h3>{heading}</h3>', f'<p>{summary}</p>',
                         panel(duplex_rows(plan.library, label="library"), cls="long", caption=caption)))
        read_tables.extend((
            f'<details><summary>{heading} read table and primer placement</summary>',
            sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                       read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                       unassigned_roles=plan.unassigned_roles, intro=intro),
            sequencing_limitation(plan),
            '</details>',
        ))
    return "\n".join((
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        *readouts,
                '<p>The diagram uses the unstaggered guide read. Published diversity '
        'bases can shift its positions. The outer guide-library primer and the '
        'cited reference disagree at one base, so its exact contact remains open.</p>',
        '<h2>From the recovered material to the two sequencing libraries</h2>',
                '<p>The recovered accessibility and guide amplicons are selected '
        'separately. Bead selection retains the accessibility library. Gel '
        'selection around 250 bp retains the guide library.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, annotations=False, first_view=(
            ("atac_library", "atac_amplicon"),
            ("guide_library", "guide_round2"),
        )),
        *read_tables,
        '<details><summary>Library evidence, oligos and source limits</summary>',
        info(M.CAVEAT), '<seq>', *oligo_rows(M.oligos()), '</seq>',
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details></main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
