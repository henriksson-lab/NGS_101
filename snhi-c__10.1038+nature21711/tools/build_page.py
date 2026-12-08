#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import snhic as M
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info

OUT = HERE.parent / "snhi-c.html"


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    plan = graph.sequencing["lane_pool"]
    library = graph.materials["library"].state
    unpaired = tuple(part.name + "'" for part in library if part.is_role_token())
    return "\n".join([
        head(M.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{M.TITLE}</h1>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        info(M.CITATION),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The original mouse pronucleus route uses two 125-base HiSeq mates '
        'from the MDA-derived library. Mapped restriction-fragment pairs '
        'provide candidate contacts, which are filtered computationally.</p>',
        sp.read_spec_table(
            [sp.read_spec(role, plan.read_lengths[role],
                          "Genomic mate from the MDA-derived contact library", "include")
             for role in plan.acquired_roles],
            "HiSeq 2500 v4. " + M.READOUT + " Primer placement and index cycles remain open."),
        panel(duplex_rows(library, label="regional pronucleus library", unpaired=unpaired),
              cls="long", caption="A DpnII-derived contact flanked by unresolved VBCF library ends."),
        info(M.LIBRARY_CAVEAT),
        '<h2>From an individual pronucleus to the contact library</h2>',
        '<p>DpnII digestion and proximity ligation mark the contact in the '
        'DNA sequence. The whole ligation mixture enters phi29 MDA, without '
        'biotin capture. Sonication precedes the facility’s library preparation '
        'and reported size selection.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("digested", "single"), ("contacts", "ligation_buffer_washed_nucleus"),
            ("amplified", "contacts"), ("fragmented", "diluted_sonication_input"),
            ("library", "vbcf_received_dna"),
        )),
        '</main>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
