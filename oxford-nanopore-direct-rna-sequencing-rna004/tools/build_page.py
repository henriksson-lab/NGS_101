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
        f'<div class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true"><h1>{protocol.TITLE}</h1>',
        f'<p class="research-notes"><a href="{protocol.NOTES}">Research notes</a></p>',
        info(protocol.SOURCE),
        '<p>The supplied SQK-RNA004 adapters prepare native polyadenylated RNA for pore entry.</p>',
        '<p><a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>How native RNA reaches the pore</h2>',
        '<p>The supplied reverse-transcription adapter attaches at the poly(A) end. '
        'Its oligo(dT) strand primes a stabilizing cDNA. The motor-bearing sequencing '
        'adapter then joins the distal end of the RNA-linked arm.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True, first_view=(
            ("adapted", "rna"), ("hybrid", "rt_template"), ("ligated", "rt_clean"),
            ("loaded_library", "loading_mix"),
        )),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        panel(loaded.state.rows(), cls="long", caption=protocol.FINAL_CAPTION),
        f'<p>{protocol.SEQUENCING_ENDING}</p>',
        sp.nanopore_read_content_table(
            plan.library, protocol.MOTOR_ADAPTER_NAME, role=role, handling=plan.read_uses[role],
        ),
        f'<p>{plan.limitation}</p></section>',
        '<details><summary>Adapter signal and exported RNA reads</summary>',
        '<p>Dorado detects RNA adapter signal and applies signal trimming before the nucleotide '
        'decoder when required. For the separate Universal Human Reference RNA comparison, '
        'Xie et al. identify the Garvan RNA004 deposit ERX12369345. Their supplementary '
        'benchmark command for Dorado v0.8.3 shows no trim override. The actual trim and '
        'first reported RNA base remain read-specific. '
        f'<a href="{protocol.XIE_SUPPLEMENT}">Xie et al., Tables S1 and S3</a> · '
        f'<a href="{protocol.DORADO_083_SIGNAL}">Dorado v0.8.3 signal pre-processing</a></p>',
        '<p>For the same reference run, ENA holds the submitted signal. A separate Dryad dataset '
        'lists aligned and unaligned sequence BAMs made with the RNA004 SUP v5.0.0 model. '
        f'<a href="{protocol.UHRR_BAM_DEPOSIT}">Dryad dataset and basecalling command</a></p>',
        '</details>',
        '<details><summary>Commercial adapter evidence and loading scope</summary>',
        f'<p>{protocol.CAVEAT}</p>',
        '<p>The model uses the guide’s water option in the RNA control slot.</p>',
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
