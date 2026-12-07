#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import scihic as M
import seqprimers as sp
from chemdraw import panel, duplex_rows, protocol_graph_panels, workflow_panel
from page import head, info
from protocol_views import sequencing_limitation

OUT = HERE.parent / "sci-hi-c.html"


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    plan, = graph.sequencing.values()
    return "\n".join([
        head(M.TITLE),
        '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        info(M.CITATION),
        info(M.SUMMARY),
        '<h2>Read layout</h2>',
        info("Paired-end 250-base reads report genomic contacts. " + M.READOUT),
        info(M.LIBRARY_CAVEAT),
        sp.read_content_table(plan.library, plan.primers,
                              read_lengths=plan.read_lengths,
                              acquired_roles=plan.acquired_roles),
        '<h2>Reaction workflow</h2>',
        protocol_graph_panels(graph, cls="long"),
        '<details><summary>Adapter-end geometry</summary>',
        workflow_panel(M.adapter_workflow(), cls="long"),
        '</details>',
        '<details><summary>Final molecule and primer positions</summary>',
        panel(duplex_rows(plan.library, label="sequencing library"), cls="small",
              caption=M.LIBRARY_CAPTION),
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   read_lengths=plan.read_lengths, show_read_content=False),
        sequencing_limitation(plan),
        '</details></div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
