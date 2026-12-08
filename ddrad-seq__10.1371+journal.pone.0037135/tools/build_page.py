#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import ddrad as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations

OUT=H.parent/"ddrad-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["checked_library"]
    acquired = tuple(primer for primer in plan.primers if primer.role in plan.acquired_roles)
    return "\n".join([
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<h2>Sequencing readout</h2>',
        '<p>Read 1 starts with the five-base inline sample barcode and the EcoRI '
        'remnant, then enters genomic DNA. The opposite MspI end carries a '
        'compatible Read 2 site. The selected mouse library has an i7 site; '
        'Read 2 and i7 acquisition and the run’s cycle counts remain open.</p>',
        sp.read_content_table(
            plan.library, plan.primers, plan.read_lengths, plan.read_uses,
            plan.acquired_roles, unassigned_roles=plan.unassigned_roles,
            read_length_basis=plan.read_length_basis),
        sp.diagram(plan.library, acquired, caption="Representative P1–insert–P2 duplex. "
                   "The arrow marks the acquired genomic read; the other two "
                   "primer sites are shown in the conditional view below."),
        '<h2>How the reads are built</h2>',
        '<p>EcoRI and MspI cut different cohesive ends into genomic DNA. The '
        'P1 adapter adds the inline barcode at the EcoRI-facing end, and P2 '
        'marks the MspI end. Size selection narrows the fragment set; PCR adds '
        'the outer arms and i7 to the retained library.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("ligated", "genomic_dna"), ("selected", "pool_cleaned"),
                        ("representative_amplification", "selected")),
        ),
        '<details><summary>Oligo orders, PCR contacts and other product classes</summary><seq>',
        *oligo_rows(M.oligos()), '</seq>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        info(M.CAVEAT), '</details>',
        '<details><summary>Conditional index and opposite-end primer placements</summary>',
        sp.section(plan.library, plan.primers, intro=M.SEQUENCING_INTRO,
                   required_roles=plan.acquired_roles, unassigned_roles=plan.unassigned_roles,
                   show_read_content=False, read_length_basis=plan.read_length_basis),
        info(plan.limitation), '</details>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
