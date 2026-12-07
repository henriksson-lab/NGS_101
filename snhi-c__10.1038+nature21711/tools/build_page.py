#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import snhic as M
import seqprimers as sp
from chemdraw import protocol_graph_panels
from page import head, info

OUT = HERE.parent / "snhi-c.html"


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    plan = graph.sequencing["lane_pool"]
    return "\n".join([
        head(M.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{M.TITLE}</h1>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        info(M.CITATION),
        '<h2>Read layout</h2>',
        sp.read_spec_table(
            [sp.read_spec(role, plan.read_lengths[role],
                          "Genomic mate from the MDA-derived contact library", "include")
             for role in plan.acquired_roles],
            "HiSeq 2500 v4. " + M.READOUT + " Primer placement and index cycles remain open."),
        info(M.LIBRARY_CAVEAT),
        '<h2>From the DpnII contact to the retained library</h2>',
        info("The opening contact was created by DpnII digestion and proximity ligation "
             "before MDA. The full preparation shows that origin and the later pooling "
             "of independent single-nucleus libraries."),
        protocol_graph_panels(graph, collapse_precursors=True,
                              first_view=(("library", "contacts"),)),
        '</main>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
