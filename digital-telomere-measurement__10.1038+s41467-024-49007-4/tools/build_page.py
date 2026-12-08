#!/usr/bin/env python3
"""Build a readout-first schematic for native human telomere capture."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import dtm
from batch_page import oligo_rows
from chemdraw import MolecularState, Workflow, panel, protocol_graph_panels, workflow_panel
from page import head, info
from seqprimers import read_spec, read_spec_table

OUT = HERE.parent / "digital-telomere-measurement.html"


def render() -> str:
    graph = dtm.protocol_graph()
    plan = graph.sequencing["loaded_library"]
    captured = graph.materials["loaded_library"].state
    initial = graph.materials["hmw_capture_input"].state
    workflow = Workflow(MolecularState("Native human chromosome end", tuple(initial.rows())),
                        track_graph=False)
    for material, title in (
        ("capture_hybrid", "INFERRED — the capture oligo pairs to the telomeric 3′ overhang"),
        ("tagged", "Capture ligation"),
        ("gap_filled", "Pol IV fills potential gaps"),
        ("motor_ligated", "The post-capture library receives AMII"),
        ("motor_cleanup_eluate", "Bead cleanup recovers the sequencing library"),
    ):
        state = graph.materials[material].state
        assembly = state.assembly if isinstance(state, dtm.CapturedPopulation) else state
        workflow.react(title, assembly.rows())

    parts = [
        head(dtm.TITLE),
        '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{dtm.TITLE}</h1>',
        '<p class="research-notes"><a href="01_digital-telomere-measurement.html">Research notes</a></p>',
        info(dtm.SOURCE),
        '<h2>Sequencing readout</h2>',
        '<p>The nanopore motor is on the capture-oligo side of the telomere in Figure 1a. '
        'Telometer uses subtelomeric alignment to identify the chromosome arm. '
        'It measures the terminal repeat tract using the start of the final two '
        'repeats before non-telomeric sequence as the subtelomeric boundary.</p>',
        read_spec_table((
            read_spec("Sequencing output", None, "Terminal telomeric repeats and flanking subtelomere", "include"),
        ), note=plan.limitation),
        panel(captured.assembly.rows(), caption="INFERRED — retained capture oligo and native chromosome end"),
        '<h2>How the library is built</h2>',
        '<p>The seven-base capture arm recognizes the chromosome’s G-rich overhang. '
        'The capture oligo carries a 24-base sample barcode, and seqTether pairs at '
        'its distal end where the motor adapter is added. The diagram follows the '
        'simplex R9 capture preparation.</p>',
        workflow_panel(workflow, cls="long"),
        '<details><summary>Full capture, cleanup and flow-cell loading</summary>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True),
        '</details>',
    ]
    for title, state, caption in dtm.panels()[2:]:
        parts.extend((f'<details><summary>{title}</summary>', panel(state.rows(), caption=caption), '</details>'))
    parts.extend(('<details><summary>Capture and tether oligo orders</summary><seq>',
                  *oligo_rows(dtm.oligos()), '</seq></details>', '</div>'))
    return "\n".join(parts)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
