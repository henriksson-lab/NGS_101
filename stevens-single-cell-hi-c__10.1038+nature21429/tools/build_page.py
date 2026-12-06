#!/usr/bin/env python3
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import stevens as M
from batch_page import render
from chemdraw import protocol_graph_panels
OUT = HERE.parent / "stevens-single-cell-hi-c.html"
page=render(M)
xt_graph = M.nextera_graph()
xt_plan, = xt_graph.sequencing.values()
page=page.rsplit('</div>',1)[0]+'<h2>Published alternative: Nextera XT</h2><p>The Nextera XT route starts from captured contacts before the CAA-adapter preparation.</p><p>'+xt_plan.limitation+'</p>'+protocol_graph_panels(xt_graph,cls="long")+'</div>'
OUT.write_text(page, encoding="utf-8")
print(f"wrote {OUT}")
