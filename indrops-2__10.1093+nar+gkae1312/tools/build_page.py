#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import Construct, duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "indrops-2.html"


def render() -> str:
    graph = chem.protocol_graph()
    readouts = []
    library_views = []
    for terminal, title, identifiers in (
        ("ivt_loaded", "IVT · HiSeq 2500 reference", "Cell barcode and UMI"),
        ("ts_loading_prep", "Template switching · v2 bead barcode",
         "Cell barcode (cycles 1–8 and 13–20), linker (9–12), UMI (21–28)"),
    ):
        plan = graph.sequencing[terminal]
        content = {"Read 1": identifiers, "Index 1 (i7)": "Sample index",
                   "Read 2": "Transcript insert"}
        read_lengths = dict(plan.read_lengths)
        if terminal == "ts_loading_prep":
            read_lengths["Read 2"] = "35–92, platform-dependent"
        reads = [
            sp.read_spec(role, read_lengths[role],
                         content[role], plan.read_uses[role])
            for role in plan.acquired_roles
        ]
        readouts.extend((f"<h3>{title}</h3>", sp.read_spec_table(reads, plan.limitation)))
        material = graph.materials[terminal]
        state = material.state
        if isinstance(state, Construct):
            unpaired = tuple(s.name + "'" for s in state if s.is_role_token())
            rows = duplex_rows(state, label="library", unpaired=unpaired)
        else:
            rows = state.rows()
        library_views.extend((f"<h3>{title}</h3>",
                              panel(rows, cls="long", caption=material.label)))

    return assemble_page(graph, (
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE), info(chem.SUMMARY),
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        f'<div class="caveat">{chem.CAVEAT}</div>', AnnotationSlot.INTRO,
        '<h2>Sequencing readout</h2>',
        info("Read assignments follow the published Methods and Supplementary Protocol 1. "
             "The v2 positions come from the published pre-processing settings. Exact "
             "primer placement remains unresolved. Supplementary Protocol 2 recommends "
             "at least 70 Read 2 cycles for its template-switching setup."),
        *readouts, AnnotationSlot.SEQUENCING, AnnotationSlot.BEFORE_WORKFLOW,
        '<h2>Library preparation</h2>', protocol_graph_panels(graph, collapse_precursors=True),
        AnnotationSlot.AFTER_WORKFLOW,
        '<details><summary>Final library diagrams</summary>', *library_views, '</details>',
        '<details><summary>Key oligo orders</summary><seq>', *oligo_rows(chem.oligos()),
        '</seq></details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
