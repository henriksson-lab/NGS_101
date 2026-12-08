#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import direct_rna as M
import seqprimers as sp
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_views import assemble_page

OUT = HERE.parent / "direct-rna.html"


def render(protocol=M):
    graph = protocol.protocol_graph()
    loaded = graph.materials["loaded_library"]
    plan = graph.sequencing[loaded.id]
    role, = plan.acquired_roles
    return assemble_page(graph, (
        head(protocol.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{protocol.TITLE}</h1>',
        f'<p class="research-notes"><a href="{protocol.NOTES}">Research notes</a></p>',
        info(protocol.SOURCE),
        '<p>The supplied SQK-RNA004 adapters prepare native polyadenylated RNA for pore entry.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.nanopore_read_content_table(
            plan.library, protocol.MOTOR_ADAPTER_NAME, role=role, handling=plan.read_uses[role],
        ),
        panel(loaded.state.rows(), cls="long",
              caption="Pore entry occurs from the RNA poly(A)/3′ end toward 5′. "
              "The native RNA supplies the base calls. The accompanying cDNA stabilizes it. "
              "The exact RLA attachment site and hybrid register remain open."),
        '<h2>How native RNA reaches the pore</h2>',
        '<p>The supplied reverse-transcription adapter attaches at the poly(A) end. '
        'It primes a stabilizing cDNA, and the sequencing adapter is then ligated '
        'to the recovered preparation.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True, first_view=(
            ("adapted", "rna"), ("hybrid", "rt_template"), ("ligated", "rt_clean"),
        )),
        '<details><summary>Commercial adapter evidence and loading scope</summary>',
        f'<p>{protocol.CAVEAT}</p>',
        '<p>The model uses the guide’s water option in the RNA control slot.</p>',
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
