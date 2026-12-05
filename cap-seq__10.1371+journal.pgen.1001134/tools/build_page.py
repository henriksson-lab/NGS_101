#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem
from chemdraw import workflow_from_protocol_graph, workflow_panel
from page import head, info

OUT=H.parent/"cap-seq.html"


def render_private():
    graph = chem.protocol_graph()
    return ''.join((
        head(chem.TITLE),
        f'<main class="wrap"><h1>{chem.TITLE}</h1>',
        f'<p><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE), info(chem.CAVEAT),
        workflow_panel(workflow_from_protocol_graph(graph, 'flowcell_library')),
        info(chem.SEQUENCING_ENDING),
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render_private(), encoding="utf-8")
    print(f"wrote {OUT}")
