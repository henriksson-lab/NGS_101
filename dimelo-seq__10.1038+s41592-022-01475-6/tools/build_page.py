#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import dimelo_seq as M
import seqprimers as sp
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations

OUT = H.parent / "dimelo-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["loaded_library"]
    library = graph.materials["loaded_library"].state
    return "\n".join([
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<h2>Sequencing readout</h2>',
        '<p>A MinION read supplies native DNA sequence and modification calls on '
        'the same molecule. Proximity to the antibody target is inferred from added m6A marks. '
        'Endogenous CpG methylation is called separately from that same signal. '
        'The primary read has variable length and no separate index.</p>',
        sp.nanopore_read_content_table(
            None, M.MOTOR_ADAPTER_NAME, role=plan.acquired_roles[0],
            handling=plan.read_uses["Read 1"]),
        panel(library.rows(), cls="long",
              caption="Motor-adapted native DNA on the SQK-LSK110 route. "
                      "The AMX-F strands are inferred (Dorado LSK110 template, Kit 14 LA bottom strand). The attachment register "
                      "is open; ONT does not publish the motor or leader."),
        '<p>Shown here is the unbarcoded SQK-LSK110 route used for CTCF and H3K9me3 '
        'profiling and their corresponding controls.</p>',
        '<h2>How the reads are built</h2>',
        '<p>Antibody-directed methylation marks accessible adenines near bound '
        'chromatin targets. Extraction preserves the marked native DNA without '
        'amplification. End preparation and motor-adaptor ligation make that '
        'same DNA available to the pore.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("native_dna", "tethered"), ("end_prepared", "native_dna"),
                        ("library", "ligation_dna_aliquot")),
        ),
        '<details><summary>Other sequencing routes and adapter evidence</summary>',
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        info(M.CAVEAT), info(plan.limitation),
        '</details>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
