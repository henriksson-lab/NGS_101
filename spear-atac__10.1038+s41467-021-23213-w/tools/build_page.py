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

OUT = HERE.parent / "spear-atac.html"

READOUTS = (
    ("atac_library", "Read 1 and Read 2 report the genomic fragment. Index 1 "
     "identifies the sample and Index 2 reads a 16-base droplet cell barcode."),
    ("guide_library", "Custom Read 1 reports the spacer. Index 1 again identifies "
     "the sample. Index 2 reads the same cell barcode to link the recovered "
     "guide to the accessibility profile."),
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
                '<p>Acquired cycle counts and the unassigned interior of the guide '
        'library remain open. The guide-library readout has no acquired Read 2.</p>',
        '<h2>From the recovered material to the two sequencing libraries</h2>',
                '<p>The guide library derives from a portion of the finished '
        'accessibility library. An accessibility aliquot is sequenced directly. '
        'Guide sequencing uses the purified supernatant that carries the recovered '
        'guide-library copies.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, annotations=False, first_view=(
            ("atac_full_library", "gem_atac_copy"),
            ("guide_library", "guide_supernatant"),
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
