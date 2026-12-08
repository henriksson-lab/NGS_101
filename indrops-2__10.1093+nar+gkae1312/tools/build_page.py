#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import Construct, duplex_rows, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "indrops-2.html"


def render() -> str:
    graph = chem.protocol_graph()
    readouts = []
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
        material_id = "ivt_library" if terminal == "ivt_loaded" else terminal
        material = graph.materials[material_id]
        state = material.state
        if isinstance(state, Construct):
            unpaired = tuple(s.name + "'" for s in state if s.is_role_token())
            rows = duplex_rows(state, label="library", unpaired=unpaired)
        else:
            rows = state.rows()
        caption = ("Indexed IVT library before addition of the separate PhiX control."
                   if terminal == "ivt_loaded" else material.label)
        readouts.extend((f"<h3>{title}</h3>", sp.read_spec_table(reads, plan.limitation),
                         panel(rows, cls="long", caption=caption)))

    return assemble_page(graph, (
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        info("The v2 identifier positions follow the published preprocessing settings. "
             "Exact primer placement remains open. Supplementary Protocol 2 recommends "
             "at least 70 Read 2 cycles for its template-switching setup."),
        *readouts,
        '<h2>Copy RNA and retain the cell identifiers by template switching</h2>',
        info("The v2 bead stub and poly(dT) extent differ between Methods and Table S1. "
             "The main Methods and Supplementary Protocol 2 also give different cDNA "
             "amplification and cleanup settings."),
        workflow_panel(workflow_from_protocol_graph(
            graph, "ts_switched", stop_steps={"choose_branch"}), cls="long"),
        '<h2>Prepare the barcode-bearing fragment for final index PCR</h2>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "ts_ligated", stop_steps={"ts_allocate_fragment_input"}), cls="long"),
        workflow_panel(workflow_from_protocol_graph(
            graph, "ts_indexed", stop_steps={"ts_allocate_index"}), cls="long"),
        '<details><summary>Independent T7 IVT library</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "ivt_loaded", stop_steps={"choose_branch"}), cls="long"), '</details>',
        '<details><summary>Full bead preparation, branch workups and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Bead and library oligo orders and source evidence</summary>',
        info(chem.CAVEAT), AnnotationSlot.INTRO, AnnotationSlot.SEQUENCING,
        AnnotationSlot.BEFORE_WORKFLOW, AnnotationSlot.AFTER_WORKFLOW,
        '<seq>', *oligo_rows(chem.oligos()), '</seq>', '</details>',
        '</main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
