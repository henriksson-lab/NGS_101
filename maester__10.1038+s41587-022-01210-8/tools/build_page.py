#!/usr/bin/env python3
"""Build the 10x cDNA branch of MAESTER."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations, sequencing_limitation
from seqprimers import diagram, read_content_table

OUT = HERE.parent / "maester.html"


def render() -> str:
    graph = chem.protocol_graph()
    plan = graph.sequencing["library"]
    return "\n".join((
        head(chem.TITLE),
        '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<h2>Sequencing readout</h2>',
        '<p>The 10x 3′ v3 branch uses the NovaSeq SP 300-cycle kit. Read 1 identifies '
        'the cell and molecule. Read 2 starts at the mitochondrial primer sequence on '
        'the P7 side and reads toward the transcript’s poly(A) end.</p>',
        read_content_table(
            plan.library, plan.primers, plan.read_lengths, plan.read_uses,
            plan.required_roles, unplaced_reads=plan.unplaced_reads,
        ),
        diagram(plan.library, (plan.primers[0],),
                caption="MT-CO1 example from Supplementary Figure 3, drawn from the P5 end"),
        sequencing_limitation(plan),
        '<p>Table 3 specifies the reverse complement for i7 demultiplexing. For i5, the '
        'forward-strand workflow uses the printed barcode and the reverse-complement '
        'workflow uses its reverse complement. The custom index primers apply to the '
        'reverse-complement workflow.</p>',
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        '<h2>How the library is built</h2>',
        '<p>The input is full-length amplified 10x cDNA before fragmentation and sample '
        'indexing. The first PCR copies mitochondrial regions while retaining their cell labels '
        'and adds i5. Twelve separate PCRs contribute to the pool. The second PCR adds the '
        'i7 arm. The open workflow follows the MT-CO1 example from mix 4.</p>',
        protocol_graph_panels(
            graph, cls="long", collapse_precursors=True,
            first_view=(("library", "pcr1_template_4"),),
        ),
        '<details><summary>Reverse-complement workflow index primer sites</summary>',
        diagram(plan.library, plan.primers[1:]),
        '</details>',
        '<details><summary>Full-length cDNA source and oligo orders</summary>',
        handoff_section(graph),
        '<seq>', *oligo_rows(chem.oligos()), '</seq>',
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
