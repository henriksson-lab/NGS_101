#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import visium as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations, sequencing_limitation

OUT = HERE.parent / "visium.html"


def render() -> str:
    graph = M.protocol_graph()
    graph.require_publishable()
    plan, = graph.sequencing.values()
    earlier_revision, revision_view = M.TOPOLOGY_PANELS[0]
    return "\n".join((
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>In Rev F, the 28-base Read 1 records the 16-base spot barcode and '
        '12-base UMI. The 90-base Read 2 maps the transcript. The ten-base i7 '
        'and i5 reads distinguish pooled samples. Each sample uses the paired '
        'indexes from its assigned TT Set A well.</p>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles),
        panel(duplex_rows(plan.library, label="Rev F sequencing library"), cls="long",
              caption=M.FINAL_CAPTION),
        sequencing_limitation(plan),
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '<h2>From the slide capture oligo to the indexed cDNA library</h2>',
        '<p>Oligo(dT)-primed copying gives each transcript its spot barcode and '
        'UMI. Second-strand synthesis precedes release into the amplification '
        'tube. The amplified cDNA is fragmented, end-prepared and adapter-ligated. '
        'In the displayed index PCR route, i7 copies the long arm of the fork, '
        'and i5 copies the new strand. Final size selection recovers the indexed library.</p>',
        info('The guide prints both on-slide cDNA strands. Transfer of the '
             'complementary strand after KOH treatment is inferred.'),
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("surface_duplex", "released_rna"),
            ("released_cdna", "surface_duplex"),
            ("tailed", "cdna_fragmentation_input"),
            ("adapted", "frag_size_select_product"),
            ("index_i5_second_product", "index_top"),
            ("index_size_select_product", "visium_amplified"),
        )),
        f'<details><summary>{earlier_revision}</summary>', revision_view, '</details>',
        '<details><summary>Computed Rev F primer sites and ordered oligos</summary>',
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   read_lengths=plan.read_lengths, show_read_content=False),
        *oligo_rows(M.oligos()),
        info(M.CAVEAT), handoff_section(graph),
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
