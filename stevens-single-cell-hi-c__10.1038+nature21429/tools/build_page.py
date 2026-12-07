#!/usr/bin/env python3
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import stevens as M
from batch_page import render
from chemdraw import protocol_graph_panels
OUT = HERE.parent / "stevens-single-cell-hi-c.html"
xt_graph = M.nextera_graph()
xt_plan, = xt_graph.sequencing.values()
alternative = (
    '<details><summary>Published Nextera XT route</summary>',
    '<p>The Nextera XT route starts from captured contacts before the CAA-adapter preparation.</p>',
    f'<p>{xt_plan.limitation}</p>',
    protocol_graph_panels(xt_graph, cls="long", collapse_precursors=True),
    '</details>',
)
page = render(M, compact_first_view=True, link_readout=True, collapse_precursors=True,
              supporting_sections=alternative)
OUT.write_text(page, encoding="utf-8")
print(f"wrote {OUT}")
