#!/usr/bin/env python3
from dataclasses import replace
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem
from chemdraw import workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT=H.parent/"cap-seq.html"


def render_private():
    graph = chem.protocol_graph()
    reference = graph.materials["amplified"].chemical_state
    primer = chem.sp.TRUSEQ['R1']
    first_read = chem.sp.section(
        reference, (replace(primer, min_anneal=len(primer.seq)),),
        heading='INFERRED — legacy PE Read 1 contact',
        intro='The vendor reference primer pairs across its full length and points into the '
              'genomic insert of the selected reference molecule.',
        required_roles=('Read 1',), show_read_content=False,
    )
    deposited = ''.join(
        f'<li><a href="https://www.ncbi.nlm.nih.gov/sra/{run}">{run}</a> — {length} bases</li>'
        for run, length in chem.DEPOSITED_RUNS
    )
    return assemble_page(graph, (
        head(chem.TITLE),
        f'<main class="wrap"><h1>{chem.TITLE}</h1>',
        f'<p><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE), info(chem.CAVEAT),
        AnnotationSlot.INTRO,
        workflow_panel(workflow_from_protocol_graph(graph, 'acquired_library')),
        AnnotationSlot.AFTER_WORKFLOW,
        first_read,
        info(chem.SEQUENCING_ENDING),
        '<h2>Deposited read lengths</h2><ul>' + deposited + '</ul>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render_private(), encoding="utf-8")
    print(f"wrote {OUT}")
