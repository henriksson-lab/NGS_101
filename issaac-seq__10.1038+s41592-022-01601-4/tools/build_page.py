#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, render_annotations

OUT = HERE.parent / "issaac-seq.html"


def render_page():
    graph = chem.protocol_graph()
    terminals = {plan.library.name: terminal for terminal, plan in graph.sequencing.items()}
    return "\n".join((
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', f'<p><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<h2>From the sorted well to the shared plate library</h2>',
        info("The workflow follows Supplementary Protocol 2's eight-cycle final PCR and 1.0× bead "
             "cleanup. The published Methods specify ten cycles and 1.2× beads."),
        workflow_panel(workflow_from_protocol_graph(
            graph, "final_common_eluate", stop_steps={"sort"}, omit_unchanged={
                "recover_plate_pool", "recover_digested", "final_pcr_allocation",
            }), cls="long", caption="Sorted well to the shared indexed plate library"),
        '<details><summary>ATAC tagging and RNA capture before well indexing</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "filled"), cls="long"), '</details>',
        '<details><summary>Complete plate preparation and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Oligo orders and plate versus droplet evidence</summary>',
        '<seq>', *oligo_rows(chem.oligos()), '</seq>', info(chem.CAVEAT),
        *(render_annotations(graph, slot, collapse_detail_views=True) for slot in AnnotationSlot),
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<p>ATAC and RNA fragments share one plate library. Index 1 identifies the sorted well; '
        'Index 2 identifies the plate and modality. RNA Read 1 also carries the 10-base UMI.</p>',
        *(f'<h3>{heading}</h3>' + SequencingReadout(terminals[library.name], caption=caption).render_library(graph)
          for heading, library, _primers, caption, _intro in chem.FINAL_LIBRARIES),
        '</section>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
