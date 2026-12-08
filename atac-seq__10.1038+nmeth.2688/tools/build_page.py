#!/usr/bin/env python3
"""Build the original ATAC-seq first-reading page."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import atac_seq as M
import seqprimers as sp
from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_views import handoff_section

OUT = HERE.parent / "atac-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["hiseq_library"]
    return "\n".join((
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<section id="sequencing-readout"><h2>Sequencing readout</h2>',
        '<p><strong>Read 1 and Read 2</strong> map the two ends of each recovered DNA fragment. '
        'Their positions report where Tn5 accessed native chromatin. <strong>Index 1</strong> '
        'identifies the sample.</p>',
        sp.diagram(plan.library, plan.primers,
                   'Representative HiSeq duplex with the example Ad2.1 index. '
                   'The Nextera arms are reconstructed from the printed PCR primers '
                   'and canonical adapter components.'),
        '</section>',
        '<h2>Retained molecular route</h2>',
        '<p>Tn5 cuts accessible DNA and transfers the two Nextera ends. The production '
        'route recovers the fragments, fills the gaps and adds the flow-cell arms and '
        'sample index by PCR. A separate qPCR aliquot determines the remaining '
        'amplification cycles. The original preparation avoids fragment-size selection.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "amplified_library", stop_steps=frozenset({"collect_nuclei"}),
            omit_unchanged=frozenset({"purify_tagmented"})),
            caption="From accessible chromatin through tagmentation to the indexed amplicon"),
        '<details><summary>Full library preparation and analytical outcomes</summary>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True), '</details>',
        '<details><summary>Read settings and sample index</summary>',
        info(M.SEQUENCING_INTRO),
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              plan.read_uses, plan.acquired_roles,
                              read_length_basis=plan.read_length_basis), '</details>',
        '<details><summary>Instrument handoff and source assumptions</summary>',
        info(M.CAVEAT), handoff_section(graph), '</details>',
        '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
