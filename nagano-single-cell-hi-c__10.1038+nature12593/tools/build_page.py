#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import nagano as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations, sequencing_limitation

OUT = HERE.parent / "nagano-single-cell-hi-c.html"


def render() -> str:
    graph = M.protocol_graph()
    graph.require_publishable()
    plan, = graph.sequencing.values()
    rows = duplex_rows(
        plan.library, label="sequencing library",
        unpaired=tuple(part.name + "'" for part in plan.library if part.is_role_token()),
    )
    return "\n".join((
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Both 40-base mates start with a three-base inline tag used to '
        'assign the pair to its nucleus library. In the illustrated CAA '
        'molecule, cycle 4 crosses the adapter–insert junction. The genomic '
        'part of each mate maps an AluI-fragment end. The analysis assigns '
        'accepted pairs to the BglII fragment ends that formed the contact. '
        'The amplification primers carry no index; the inline tags alone '
        'separate the cells pooled in a lane.</p>',
        panel(rows, cls="long", caption=M.FINAL_CAPTION + ' The interior BglII '
              'junction records the ligated contact. The two AluI ends form '
              'the insert boundaries.'),
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '<h2>From the bulk ligation to the library from one nucleus</h2>',
        '<p>Filled BglII ends form contacts while the nuclei are together. One '
        'ligated nucleus is then isolated. After crosslink reversal, streptavidin '
        'retains the biotin-bearing junctions. AluI shortens the captured DNA. '
        'dA-tailing permits ligation of the three-base adapter, and PCR and '
        'gel selection recover the final library.</p>',
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("contacts", "cut"),
            ("nucleus", "post_ligation_wash_out"),
            ("captured", "nucleus"),
            ("alui_cut", "capture_wash_out"),
            ("tailed", "alui_wash_out"),
            ("ligated", "tail_wash_out"),
            ("amplified", "adapter_wash_out"),
            ("size_selected_library", "cleaned"),
        )),
        '<details><summary>Read table, historical primer sites and CAA oligo orders</summary>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              plan.read_uses, plan.acquired_roles,
                              unassigned_roles=plan.unassigned_roles),
        sequencing_limitation(plan),
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                   unassigned_roles=plan.unassigned_roles, show_read_content=False),
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        info(M.CAVEAT), handoff_section(graph),
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '<details><summary>Source scope and restriction variants</summary>',
        '<p>This model follows the BglII library in the 2013 Supplementary Methods. '
        'The source also mentions DpnII for some libraries. The 2015 detailed protocol '
        'is a separate source version.</p>',
        '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
