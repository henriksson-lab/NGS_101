#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import deposited_read_layouts, render_annotations
OUT=H.parent/"tab-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    plan = graph.sequencing['h1_submission']
    return '\n'.join([
        head(chem.TITLE), '<div class="wrap">', f'<h1>{chem.TITLE}</h1>',
        info(chem.SOURCE), info('Private preview. The study oligo orders remain under review.'),
        '<h2>Sequencing readout</h2>',
        '<p>The H1 sample uses paired-end reads of converted genomic DNA. At an informative '
        'site, retained C reports protected 5hmC and T reports converted C or 5mC. '
        'Incomplete conversion can affect those calls.</p>',
        info(chem.SEQUENCING_INTRO), info(plan.limitation),
        '<details><summary>Deposited read lengths</summary>', deposited_read_layouts(plan), '</details>',
        '<h2>From the genomic DNA to the copied library</h2>',
        protocol_graph_panels(graph, private_preview=True, first_view=(('library', 'fragmented'),)),
        '<details><summary>Reference reaction and end-geometry diagrams</summary>',
        info(chem.CAVEAT),
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '</details>', f'<p><a href="{chem.NOTES}">Research notes</a></p>', '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
