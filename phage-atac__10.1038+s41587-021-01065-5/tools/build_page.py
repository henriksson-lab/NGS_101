#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from chemdraw import MolecularState, Workflow, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_views import SequencingReadout, assemble_page

OUT = HERE.parent / "phage-atac.html"


def route(graph, start, steps):
    material = graph.materials[start]
    flow = Workflow(MolecularState(material.label, tuple(material.state.rows())), track_graph=False)
    for key, action in steps:
        target = graph.materials[key]
        flow.react(action, target.state.rows(), name=target.label)
    return workflow_panel(flow)


def render_page():
    graph = chem.protocol_graph().require_publishable()
    return assemble_page(graph, (
        head("PHAGE-ATAC"),
        '<main class="wrap" data-protocol-complete="true"><h1>PHAGE-ATAC</h1>',
        '<p>Cells are stained with phage that display nanobodies. Each phagemid carries a '
        'PAC tag, a copy of Nextera Read 1 placed so that the 10x scATAC gel-bead oligo copies '
        'the nanobody gene. One droplet barcode therefore marks both the accessible chromatin '
        'and the phage-derived tags (PDTs) of a cell; for chromatin, the bead oligo copies '
        'fragments that Tn5 tagged with s5 and s7 adapters. <a href="#sequencing-readout">Sequencing readout</a></p>',
        f'<p><a href="{chem.PAPER}">{chem.DEFINITION.citation}</a></p>',
        info('INFERRED — the gel-bead oligo, SI-PCR Primer B and i7 sample-index primer are standard '
             '10x Chromium Single Cell ATAC parts, drawn from the 10x v1 user guide (CG000168 Rev A). '
             'The PAC tag, FR3 handle, EF147 and EF91 come from the published Supplementary Table 1. '
             'The clone-specific CDR3 region and the sample-index member are not drawn.'),
        '<h2>Phage-derived tag library</h2>',
        '<p>In the droplet, the bead oligo pairs with the PAC tag and copies the nanobody gene '
        'back to the FR3 handle. EF91 adds a mosaic end and s7 at the handle, and the 10x '
        'sample-index PCR adds P7 and the index.</p>',
        route(graph, "occupied_phagemids", (
            ("pdt_barcoded", "Copy the phagemid from the PAC tag with the barcoded bead oligo"),
            ("pdt_ef91_copy_product", "EF91 copies the barcoded strand from the FR3 handle"),
            ("pdt_amplicon", "EF147 and EF91 amplify the PDT fragment"),
            ("pdt_library", "Add P7 and the sample index"),
        )),
        '<h2>Chromatin accessibility library</h2>',
        route(graph, "occupied", (
            ("filled", "Fill the Tn5 gaps"),
            ("atac_barcoded", "Copy the fragment with the barcoded bead oligo"),
            ("atac_library", "Add P7 and the sample index"),
        )),
        '<details><summary>Full PDT and ATAC preparation, including cleanups and the eluate split</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "pdt_library")),
        workflow_panel(workflow_from_protocol_graph(graph, "atac_library", stop_steps={"split_readouts"})),
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        '<p>PDT and ATAC libraries were pooled and sequenced together. The 16-base barcode read '
        'joins each PDT to the chromatin fragments of the same cell.</p>',
        '<h3>Phage-derived tag library</h3>',
        SequencingReadout(
            "pdt_library", caption="INFERRED — PDT library with 10x scATAC ends",
            note="Read 2 starts with the FR3 handle and continues into the CDR3 that identifies the "
                 "phage clone; for hashtags PH-C and PH-D the barcode is read in Read 1 "
                 "(Supplementary Table 4).").render_library(graph),
        '<h3>Chromatin accessibility library</h3>',
        SequencingReadout(
            "atac_library", caption="INFERRED — 10x scATAC library",
            note="Read 1 and Read 2 map the two ends of an accessible chromatin fragment.").render_library(graph),
        '</section>',
        f'<details><summary>PDT PCR primer orders</summary><p>{"<br>".join(chem.oligos())}</p></details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
