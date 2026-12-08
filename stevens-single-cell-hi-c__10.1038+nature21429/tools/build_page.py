#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import stevens as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import Scene, duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations

OUT = HERE.parent / "stevens-single-cell-hi-c.html"


def render() -> str:
    graph = M.protocol_graph()
    graph.require_publishable()
    plan, = graph.sequencing.values()
    xt_graph = M.nextera_graph()
    xt_plan, = xt_graph.sequencing.values()
    xt_order = Scene()
    xt_order.strand("XT identifier order", xt_plan.library.segments,
                    label="Regional Nextera XT reference")
    return "\n".join((
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>In the adapter-ligation route, both 75-base mates begin with the '
        'three-base inline tag for the nucleus library in the pool. On the '
        'displayed CAA molecule, cycle 4 crosses the adapter–insert junction '
        'before the genomic sequence. The remaining sequences map the two '
        'genomic arms. The analysis assigns them to MboI restriction fragments '
        'and filters the pair before calling a contact. A separate index '
        'acquisition recipe remains unassigned.</p>',
        sp.read_spec_table(M.READ_SPECS, sp.PARTIAL_GEOMETRY_NOTE),
        panel(duplex_rows(plan.library, label="sequencing library",
                          unpaired=tuple(part.name + "'" for part in plan.library if part.is_role_token())),
              cls="long",
              caption="Representative adapter-ligation library with the published CAA tag. "
                      "Reads enter the insert from opposite AluI-fragment ends. "
                      "The interior biotin-filled MboI junction records the ligated contact."),
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '<h2>Retained MboI contact through the CAA-tagged library</h2>',
        '<p>Each nucleus is isolated before MboI digestion. Biotin fill-in marks '
        'the ends that proximity ligation joins. Streptavidin retains those contacts. '
        'AluI then fragments the captured DNA. dA-tailing permits ligation of the '
        'three-base adapter, and PCR and size selection retain the final library.</p>',
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("contacts", "cut"),
            ("captured", "reversed_contacts"),
            ("fragments", "capture_wash_out"),
            ("tailed", "alui_wash_out"),
            ("ligated", "tail_wash_out"),
            ("amplified", "pcr_native_strand"),
            ("library", "pooled_adapter_libraries"),
        )),
        '<details><summary>Separate Nextera XT library and sample indexes</summary>',
        '<p>The Nextera XT route starts from captured contacts and uses a separate '
        'dual-index library preparation.</p>',
        info(xt_plan.limitation),
        panel(xt_order.rows(), caption="Regional Nextera XT endpoint. The exact i5/i7 "
                                      "members and physical sequencing contacts remain open."),
        protocol_graph_panels(xt_graph, collapse_precursors=True),
        '</details>',
        '<details><summary>CAA primer placement and ordered oligos</summary>',
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   read_lengths=plan.read_lengths, unassigned_roles=plan.unassigned_roles,
                   show_read_content=False),
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        info(M.CAVEAT), handoff_section(graph),
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
