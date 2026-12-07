#!/usr/bin/env python3
"""Build native PLAC-seq library workflow and paired-read interpretation."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from chemdraw import duplex_rows, panel
from page import head, info
from protocol_views import WorkflowSection, assemble_page

OUT = HERE.parent / "plac-seq.html"


def render() -> str:
    spec = chem.SPEC
    graph = spec.protocol_graph()
    plan, = graph.sequencing.values()
    library = plan.library
    unpaired = tuple(s.name + "'" for s in library if s.is_role_token())
    reads = sp.read_spec_table(tuple(
        sp.read_spec(role, "unassigned", "Genomic mate aligned independently before contact pairing",
                     plan.read_uses[role])
        for role in plan.acquired_roles
    ), plan.limitation)
    return assemble_page(graph, (
        head(spec.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{spec.TITLE}</h1>', info(spec.SOURCE), info(spec.SUMMARY),
        f'<p class="research-notes"><a href="{spec.NOTES}">Research notes</a></p>',
        f'<div class="caveat">{spec.CAVEAT}</div>',
        '<h2>Sequencing readout</h2>', reads,
        '<h2>Library preparation</h2>', WorkflowSection('PLAC-seq library preparation'),
        '<details><summary>Supporting library endpoint</summary>',
        panel(duplex_rows(library, label="library", unpaired=unpaired),
              cls="long", caption=spec.FINAL_CAPTION),
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
