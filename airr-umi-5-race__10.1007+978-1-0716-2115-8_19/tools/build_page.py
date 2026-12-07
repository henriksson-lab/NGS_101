#!/usr/bin/env python3
"""Build the AIRR-seq molecular workflow and readout."""
import sys
from pathlib import Path

H = Path(__file__).resolve().parent
sys.path[:0] = [str(H), str(H.parents[1] / "lib")]

import airr_umi as M
import seqprimers as sp
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_views import sequencing_limitation

OUT = H.parent / "airr-umi-5-race.html"


def render(protocol=M) -> str:
    graph = protocol.protocol_graph()
    plan, = graph.sequencing.values()
    read_specs = (
        sp.read_spec('Read 1', '300 (recommended)', 'BCR constant-region side into the rearranged variable region', 'include'),
        sp.read_spec('Read 2', '300 (recommended)', '12-nt UMI, 7-nt linker/template-switch interval, then leader and V region',
                     'extract_then_include'),
        sp.read_spec('Index 1 (i7)', '8-nt identifier', 'Sample index D701–D712', 'demultiplex'),
        sp.read_spec('Index 2 (i5)', '8-nt identifier', 'Sample index D501–D504 in MiSeq read orientation', 'demultiplex'),
    )
    return "\n".join([
        head(protocol.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{protocol.TITLE}</h1>', info(protocol.SOURCE),
        '<p class="caveat">Figure 5 labels a 4-bp linker followed by an unsized template-switch '
        'block. The written trimming method assigns 7 bases to the combined interval. '
        'The diagram follows that combined length.</p>',
        '<h2>Sequencing readout</h2>',
        '<p>Recommended MiSeq Reagent Kit v3 run. The index widths describe the physical '
        'identifiers. The chapter’s Read 2 example anchors the trimming instructions.</p>',
        sp.read_spec_table(read_specs),
        '<p>The chapter’s example Read 2 reports <code>' + protocol.READ2_LINKER_EXAMPLE +
        '</code> immediately after the UMI. The workflow shows its inferred complementary '
        'tract on the depicted library strand. The kit linker and template-switch contributions '
        'remain unresolved.</p>',
        sequencing_limitation(plan),
        '<h2>Library preparation</h2>',
        protocol_graph_panels(graph, annotations=True, collapse_precursors=True,
                              first_view=(("library", "first_strand"),)),
        f'<p class="research-notes"><a href="{protocol.NOTES}">Research notes</a></p>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
