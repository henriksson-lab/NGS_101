#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info

OUT = HERE.parent / "fast-atac.html"


def render() -> str:
    graph = chem.protocol_graph()
    plan = graph.sequencing["library"]
    return "\n".join([
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The paired genomic reads enter the same accessible-DNA fragment from '
        'opposite mosaic ends. The i7 and i5 reads each supply an eight-base sample '
        'index. The individual index members in this library example remain open.</p>',
        sp.diagram(plan.library, plan.primers, caption=chem.FINAL_CAPTION),
        '<h2>How the reads are built</h2>',
        '<p>Digitonin permeabilizes the sorted primary blood cells during Tn5 '
        'transfer. The selected fragments carry distinct S5 and S7 arms. Gap '
        'filling prepares those ends for the first PCR, which adds the sample '
        'indexes and flow-cell arms. A separate qPCR sample sets the cycle count '
        'for the retained library.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "amplified", stop_steps=frozenset({"pellet_cells"})),
            caption="From sorted primary blood cells to the amplified accessible-DNA library"),
        '<details><summary>Full library preparation and analytical outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Read settings and sample indexes</summary>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles, read_length_basis=plan.read_length_basis), '</details>',
        '<details><summary>Oligo orders, amplification sources and primer placements</summary><seq>',
        *oligo_rows(chem.oligos()), '</seq>',
        info(chem.CAVEAT),
        sp.section(plan.library, plan.primers, intro=chem.SEQUENCING_INTRO,
                   required_roles=plan.acquired_roles, read_lengths=plan.read_lengths,
                   read_uses=plan.read_uses, show_read_content=False,
                   read_length_basis=plan.read_length_basis),
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
