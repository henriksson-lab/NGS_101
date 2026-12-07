#!/usr/bin/env python3
"""Build the ES-1 production workflow and readout."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page, sequencing_limitation

OUT = HERE.parent / "mario.html"


def render() -> str:
    graph = chem.protocol_graph()
    plan, = graph.sequencing.values()
    library = plan.library
    unpaired = tuple(part.name + "'" for part in library if part.is_role_token())
    return assemble_page(graph, [
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        '<p>The ES-1 library captures RNA pairs joined by a biotinylated linker. '
        'Paired-end reads report the two RNA-derived ends. Native post-DSN strand pairing '
        'remains unassigned.</p>',
        AnnotationSlot.INTRO,
        '<h2>Library preparation</h2>', AnnotationSlot.BEFORE_WORKFLOW,
        protocol_graph_panels(graph, collapse_precursors=True),
        '<h2>Final sequencing library</h2>',
        panel(duplex_rows(library, label="ES-1 library", unpaired=unpaired), caption=chem.FINAL_CAPTION),
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table(chem.READ_SPECS, chem.READ_SPECS_NOTE),
        sequencing_limitation(plan),
        AnnotationSlot.SEQUENCING,
        '<details><summary>Read 1 primer placement</summary>',
        sp.section(library, plan.primers, required_roles=plan.acquired_roles,
                   read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                   unplaced_reads=plan.unplaced_reads, show_read_content=False),
        '</details>',
        '<details><summary>DP5 and DP3 primer contacts</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '<details><summary>Oligo orders and research notes</summary>',
        '<seq>', *oligo_rows(chem.SPEC.oligos()), '</seq>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '</details>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
