#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations
import seqprimers as sp

OUT = HERE.parent / "issaac-seq.html"


def render_page():
    graph = chem.protocol_graph()
    plans = {plan.library.name: plan for plan in graph.sequencing.values()}
    return "\n".join((
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', f'<p><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<h2>Sequencing readout</h2>',
        '<p>ATAC and RNA fragments share one plate library. Index 1 identifies the sorted well; '
        'Index 2 identifies the plate and modality. RNA Read 1 also carries the 10-base UMI.</p>',
        info(chem.PLATE_RUN_SCOPE),
        *(f'<h3>{heading}</h3>' + panel(duplex_rows(library, label=heading), cls="long", caption=caption)
          + sp.read_content_table(library, primers, read_lengths=plans[library.name].read_lengths,
                                  read_uses=plans[library.name].read_uses,
                                  acquired_roles=plans[library.name].acquired_roles)
          for heading, library, primers, caption, _intro in chem.FINAL_LIBRARIES),
        '<h2>Add the well barcode during in-well preamplification</h2>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "pre", stop_steps={"sort"}), cls="long"),
        '<h2>Add the plate and modality index in the shared PCR</h2>',
        info("The workflow follows Supplementary Protocol 2's eight-cycle final PCR and 1.0× bead "
             "cleanup. The published Methods specify ten cycles and 1.2× beads."),
        workflow_panel(workflow_from_protocol_graph(
            graph, "final_common_eluate", stop_steps={"final_pcr_allocation"}), cls="long"),
        '<details><summary>ATAC tagging and RNA capture before well indexing</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "filled"), cls="long"), '</details>',
        '<details><summary>Complete plate preparation and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Primer contacts, oligo orders and plate versus droplet evidence</summary>',
        *(sp.section(library, primers, heading=f"Sequencing primers: {heading}", intro=intro,
                     required_roles=plans[library.name].required_roles,
                     show_read_content=False)
          for heading, library, primers, _caption, intro in chem.FINAL_LIBRARIES),
        '<seq>', *oligo_rows(chem.oligos()), '</seq>', info(chem.CAVEAT),
        *(render_annotations(graph, slot, collapse_detail_views=True) for slot in AnnotationSlot),
        '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
