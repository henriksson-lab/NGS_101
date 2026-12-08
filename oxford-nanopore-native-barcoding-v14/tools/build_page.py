#!/usr/bin/env python3
"""Build the native barcode readout and retained library route."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import native_barcoding as M
import seqprimers as sp
from chemdraw import panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info

OUT = HERE.parent / "native-barcoding-v14.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["loaded_library"]
    role, = plan.acquired_roles
    library = graph.materials["loaded_library"].state
    workflow = workflow_from_protocol_graph(
        graph, "library_clean", stop_steps=frozenset({"normalise"}),
        omit_unchanged=frozenset({"stop", "pool_cleanup"}),
    )
    return "\n".join((
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        '<p>The motor guides one DNA strand through the pore. Its variable-length '
        'read carries genomic sequence and an inline barcode for assigning the '
        'read to a sample.</p>',
        panel(library.rows(omit=("DCS control", "other samples", "motor association")),
              cls="long", caption="INFERRED — one regional genomic strand with the published NB01 barcode."),
        sp.nanopore_read_content_table(plan.library, M.MOTOR_ADAPTER_NAME, role=role,
                                      handling=plan.read_uses[role]),
        '<p>The barcode offset, strand-entry polarity and exact attachment to '
        'the motor-bearing Native Adapter remain unassigned.</p>',
        '<h2>From dA-tailed samples to the barcoded pool</h2>',
        '<p>Each sample receives its own barcode before pooling. The pooled barcode '
        'ends provide the hooks for the motor-bearing Native Adapter.</p>',
        workflow_panel(workflow, cls="long",
                       caption="End-prepared DNA through barcode addition, pooling and Native Adapter ligation"),
        '<details><summary>Full preparation, library fractions and flow-cell loading</summary>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True),
        '</details>',
        '<details><summary>Conditional barcode-hook pairing</summary>',
        '<p>The published barcode analysis flanks allow this candidate alignment. '
        'Their reverse context ends in six bases complementary to the published '
        'Native Adapter overhang. The forward context leaves one terminal dT. '
        'The alignment tests sequence compatibility. The physical barcode adapter '
        'strands and occupied junction remain unresolved.</p>',
        panel(M.barcode_analysis_contact().rows(), cls="long",
              caption="INFERRED — local contact from the NB01 analysis contexts and the native-adapter DNA strands"),
        '</details>',
        '<details><summary>Barcode sequences and source manuals</summary>',
        info(M.SOURCE), '<seq>', *M.oligos(), '</seq>',
        '</details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
