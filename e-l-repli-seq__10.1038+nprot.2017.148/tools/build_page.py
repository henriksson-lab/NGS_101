#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations, sequencing_limitation

OUT = HERE.parent / "el-repli-seq.html"


def render() -> str:
    spec = chem.SPEC
    graph = spec.protocol_graph()
    graph.require_publishable()
    plan, = graph.sequencing.values()
    rows = duplex_rows(
        plan.library, label="sequencing library",
        unpaired=tuple(part.name + "'" for part in plan.library if part.is_role_token()),
    )
    return "\n".join((
        head(spec.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{spec.TITLE}</h1>', info(spec.SOURCE),
        f'<p class="research-notes"><a href="{spec.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Read 1 maps BrdU-enriched nascent DNA. Distinct i5/i7 pairs identify '
        'the early- and late-S libraries after pooling. Comparing their normalized '
        'genomic coverage gives replication timing. The protocol recommends 50-base '
        'single-end reads. Longer or paired reads are an option for applications '
        'such as SNP phasing.</p>',
        sp.read_content_table(
            plan.library, plan.primers, plan.read_lengths, plan.read_uses,
            plan.acquired_roles, unassigned_roles=plan.unassigned_roles,
            read_length_basis=plan.read_length_basis,
        ),
        panel(rows, cls="long",
              caption="Representative indexed structure shared by the separately prepared S-phase "
                      "libraries. Each fraction receives its own pair of eight-base index members."),
        sequencing_limitation(plan),
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '<h2>From the sorted S-phase fractions to the tagged sequencing pool</h2>',
        '<p>The BrdU pulse marks newly synthesized DNA. Sorting creates an early '
        'and a late fraction before library preparation. The open view follows '
        'the early-S branch through hairpin ligation, USER opening, strand '
        'separation and BrdU immunoprecipitation. After indexing, the independently '
        'processed libraries contribute to one pool.</p>',
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("early_cells", "brdu_labelled_cells"),
            ("early_opened", "early_fragments"),
            ("early_selected", "early_cleaned"),
            ("early_amplified", "early_ip_dna"),
            ("representative_lane_pool", "early_lane_contribution"),
        )),
        '<details><summary>Late-S fraction library preparation</summary>',
        '<p>The late-S fraction uses the same library chemistry and its own index pair.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "late_library", stop_steps={"sort_fractions"})),
        '</details>',
        '<details><summary>Primer placement, ordered oligos and reference geometry</summary>',
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                   unassigned_roles=plan.unassigned_roles,
                   read_length_basis=plan.read_length_basis, show_read_content=False),
        info(spec.CAVEAT), handoff_section(graph),
        '<seq>', *oligo_rows(spec.oligos()), '</seq>',
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
