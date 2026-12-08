#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import snhic as M
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_views import deposited_read_layouts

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
        '<p><strong>Read 1 and Read 2</strong> map genomic DNA from opposite ends of an '
        'MDA-derived fragment. Mapped restriction-fragment pairs supply candidate '
        'contacts after computational filtering. Index acquisition is unassigned.</p>',
        '<p>The matched mouse pronucleus archive records two 125-base deposited reads.</p>',
        panel(duplex_rows(library, label="regional pronucleus library", unpaired=unpaired),
              cls="long", caption="A DpnII-derived contact flanked by unresolved VBCF library ends."),
        info(M.LIBRARY_CAVEAT),
        '<h2>From digested pronucleus DNA to the contact library</h2>',
        '<p>Proximity ligation joins DpnII ends in the same nucleus. Phi29 amplifies '
        'the ligation mixture. Sonication precedes the facility’s library preparation '
        'and reported size selection. The preparation uses no biotin capture.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("library", "digested"),
        )),
        '<details><summary>HiSeq read lengths, contact filtering and primer limits</summary>',
        sp.read_spec_table(
            [sp.read_spec(role, plan.read_lengths[role],
                          "Genomic mate from the MDA-derived contact library", "include")
             for role in plan.acquired_roles],
            "HiSeq 2500 v4. " + M.READOUT + " Primer placement and index cycles remain open."),
        deposited_read_layouts(plan),
        '</details>',
        '</main>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
