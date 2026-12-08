#!/usr/bin/env python3
"""Build the commercial Proxiome v2 linkage and readout page."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import pna
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations

OUT = HERE.parent / "pna.html"


def render() -> str:
    graph = pna.protocol_graph()
    library = graph.materials["library"].state
    unpaired = tuple(part.name + "'" for part in library if part.is_role_token())
    reference_title, historical, description = pna.PAPER_V1_REFERENCE
    return "\n".join((
        head(pna.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{pna.TITLE}</h1>', info(pna.SOURCE),
        '<p>A sequenced linker identifies two nearby antibody-labelled molecules '
        'on a cell surface. Their protein IDs name the targets, and their molecular '
        'identifiers let multiple links refer to the same node.</p>',
        '<section id="sequencing-readout"><h2>Sequencing readout</h2>',
        '<p>The displayed construct and recommended 44/8/8/78 readout are '
        'for the commercial Proxiome v2 kit. The published paper used Immuno '
        '155 v1.0 and reports the same biological mate lengths. Its variant '
        'has a separate internal-amplicon reference below.</p>',
        sp.read_spec_table(pna.READ_SPECS),
        panel(duplex_rows(library, label="commercial v2", unpaired=unpaired),
              cls="long", caption=pna.FINAL_CAPTION),
        '<p>Read 1 starts at the type-1 address. Read 2 approaches the type-2 '
        'address from the opposite end and covers the edge identifier. The '
        'default demultiplexing uses i7, while i5 is acquired and masked.</p>',
        '</section>', '<h2>Retained molecular route</h2>',
        '<p>The bound antibody address is copied into a padlock circle and '
        'amplified locally. A linker copies the addresses of nearby type-1 '
        'and type-2 products. Amplification retains the pair and installs '
        'the sample indexes.</p>',
        '<p>The published v1.0 preparation reports 10 minutes of RCA and '
        '1,000 cells per PCR. The commercial v2 route shown here uses 15 minutes '
        'of RCA and the manual’s 8,000-cell option.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("links", "stabilized"),
                                          ("preamp", "released"),
                                          ("indexed", "index_template"))),
        f'<details><summary>{reference_title}</summary>',
        panel(duplex_rows(historical), caption=description), '</details>',
        '<details><summary>Reference link topologies and version evidence</summary>',
        *(f'<details><summary>{title}</summary>{markup}</details>'
          for title, markup in pna.LINK_TOPOLOGY_PANELS),
        info(pna.CAVEAT), render_annotations(graph, AnnotationSlot.INTRO, collapse_detail_views=True),
        handoff_section(graph), '</details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
