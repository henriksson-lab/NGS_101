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
        '<p>A different native barcode is ligated to each genomic DNA sample. '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From dA-tailed samples to the barcoded pool</h2>',
        '<p>End preparation gives the insert a 3′ dA at each end. The matching dT '
        'of the barcode adapter binds each prepared end. Pooling preserves the '
        'sample barcodes, and the exposed barcode hooks accept the motor-bearing Native Adapter.</p>',
        workflow_panel(workflow, cls="long",
                       caption="End-prepared DNA through NB01 addition, pooling and Native Adapter ligation"),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        panel(library.rows(omit=("other samples", "residual classes")), cls="long",
              caption="Inferred NB01 genomic DNA with Native Adapters on both ends"),
        sp.read_spec_table((sp.ReadContent(role, "Not fixed",
                           "Genomic sequence after the leading inline NB01. Reads spanning the insert can reach the distal barcode.",
                           plan.read_uses[role]),),
                           "A motor on the Native Adapter feeds a DNA strand through the pore."),
        f'<p>{plan.limitation}</p></section>',
        '<details><summary>Full preparation, library fractions and flow-cell loading</summary>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True),
        '</details>',
        '<details><summary>Barcode sequences and source manuals</summary>',
        info(M.SOURCE),
        f'<p><a href="{M.WORKFLOW_FIGURE}">Native Barcoding Kit 24 V14 workflow figure</a></p>',
        '<seq>', *M.oligos(), '</seq>',
        '</details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
