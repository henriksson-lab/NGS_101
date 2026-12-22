#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import bacdrop as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import MolecularState, Row, Workflow, duplex_rows, panel, protocol_graph_panels, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "bacdrop.html"


def retained_route(graph):
    states = graph.materials
    barcoded = states["dual_barcoded_cdna"]
    route = Workflow(MolecularState(barcoded.label, tuple(barcoded.state)), track_graph=False)
    route.react("Enrich with P5 partial and SMRT_PCR",
                duplex_rows(M.ENRICHMENT_TEMPLATE, label="Enriched cDNA"),
                name="Recovered and enriched cDNA")
    route.react("INFERRED — Tagment with Nextera XT to create the opposite read end",
                duplex_rows(M.TAGMENTED_FRAGMENT, label="Tagmented fragment"),
                name="Fragment retaining the bead end and a Tn5 end",
                note="INFERRED — Read 2 enters through the standard Nextera XT mosaic-end/S7 arm "
                     "left by Tn5; the article names the kit but does not print its adapters.")
    route.react("Add the sample index and complete the sequencing library",
                duplex_rows(states["indexed_pcr"].state, label="Indexed cDNA"),
                name="Indexed product retained after cleanup")
    return workflow_panel(route, cls="long")


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["library"]
    library = plan.library
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The 60-base Read 1 enters through the UMI and plate barcode before '
        'the cDNA. The 39-base Read 2 enters cDNA from the opposite, tagmented end. '
        'The eight-base Index 1 (i7) supplies sample identity. The 16-base '
        'Index 2 (i5) provides the droplet barcode. The plate and '
        'droplet barcodes together identify a cell.</p>',
        panel(duplex_rows(library, label="BacDrop library"), cls="long", caption=M.FINAL_CAPTION),
        info(M.CAVEAT),
        '<h2>From the recovered dual-barcoded cDNA to the sequencing library</h2>',
        retained_route(graph),
        '<details><summary>Read assignments, primer sites and run settings</summary>',
        AnnotationSlot.SEQUENCING,
        sp.section(library, plan.primers, intro=M.SEQUENCING_INTRO,
                   required_roles=plan.acquired_roles or tuple(p.role for p in plan.primers),
                   read_lengths=plan.read_lengths, read_uses=plan.read_uses or None,
                   unassigned_roles=plan.unassigned_roles, read_length_basis=plan.read_length_basis),
        '</details>',
        '<details><summary>Source oligos and reference views</summary>',
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW, *oligo_rows(M.oligos()), '</details>',
        '<details><summary>Complete preparation and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), AnnotationSlot.AFTER_WORKFLOW,
        '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
