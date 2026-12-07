#!/usr/bin/env python3
"""Build the oxBS and matched bisulfite schematic."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from chemdraw import duplex_rows, panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page

OUT = HERE.parent / "oxbs-seq.html"


def render() -> str:
    spec = chem.SPEC
    graph = spec.protocol_graph()
    endpoints = []
    for title, library, caption in (
        ("2013 oxBS reference endpoint", spec.FINAL_LIBRARY, spec.FINAL_CAPTION),
        *spec.EXTRA_MOLECULAR_STATES,
    ):
        unpaired = tuple(s.name + "'" for s in library if s.is_role_token())
        endpoints.extend((f"<h3>{title}</h3>",
                          panel(duplex_rows(library, label="library", unpaired=unpaired),
                                cls="long", caption=caption)))
    return assemble_page(graph, (
        head(spec.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{spec.TITLE}</h1>', info(spec.SOURCE), info(spec.SUMMARY),
        f'<p class="research-notes"><a href="{spec.NOTES}">Research notes</a></p>',
        f'<div class="caveat">{spec.CAVEAT}</div>', AnnotationSlot.INTRO,
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table(spec.READ_SPECS),
        info(spec.SEQUENCING_ENDING),
        '<p>Both branches report 5mC as C. Original 5hmC reports C in ordinary BS '
        'and T in oxBS. Compare the matched libraries to estimate 5hmC.</p>',
        '<p>The 2013 reference shows inferred TruSeq dT and insert dA junction bases. '
        'The complete historical strand orders remain open.</p>',
        WorkflowSection('2013 oxBS and matched BS library preparation'),
        '<details><summary>Supporting endpoints and interpretation</summary>',
        *endpoints, AnnotationSlot.AFTER_WORKFLOW, '</details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
