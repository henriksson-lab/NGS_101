#!/usr/bin/env python3
"""Build ScISOr-seq2 workflow and source-qualified long-read outputs."""
from dataclasses import replace
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import MolecularState, Scene, Workflow, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_views import assemble_page, sequencing_limitation

OUT = HERE.parent / "scisor-seq2.html"


def representative_strand(material, name, label):
    source = material.state.strands[name]
    parts = []
    for part in source.segs:
        if part.feature == M.CELL:
            part = replace(part, top="[cell barcode]")
        elif part.feature == M.UMI:
            part = replace(part, top="[UMI]")
        elif part.is_role_token():
            part = replace(part, top="[cDNA]")
        parts.append(part)
    display = Scene()
    display.strand(name, parts, label=label)
    return tuple(display.rows())


def retained_lap_cap(graph):
    """Follow a selected cDNA class in the PacBio-directed LAP-CAP experiment."""
    materials = graph.materials
    initial = representative_strand(materials["pac_source"], "sourceA", "Native 10x cDNA strand")
    route = Workflow(MolecularState("PacBio-directed input", initial), track_graph=False)
    for action, product, strand, label, explanation in (
        ("Copy the barcode-bearing cDNA with Partial Read 1", "pb_linear",
         "TSO-complete asymmetric copy", "Conditional first copy reaching the Partial TSO site",
         "The one-primer reaction enriches compatible templates. The diagram shows one candidate daughter."),
        ("Amplify with Partial Read 1 and Partial TSO", "pb_exponential_out",
         "daughter", "Two-primer LAP product",
         "Partial TSO can copy the selected daughter when the first extension reaches its contact."),
        ("Capture the exon-probe complexes on streptavidin beads", "pb_captured",
         "daughter", "Representative cDNA from the bead fraction",
         "Blockers are added before exon probes. Occupied hybrid positions remain open."),
        ("Amplify on the beads and recover the supernatant", "pb_supernatant",
         "daughter", "Enriched cDNA carried into PacBio library preparation",
         "The amplified supernatant is physically separated from the bead-bound fraction."),
    ):
        route.react(action, representative_strand(materials[product], strand, label),
                    name=label, note=explanation)
    return workflow_panel(route)


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    pacbio = graph.sequencing["pacbio_library"]
    ont = graph.sequencing["ont_loaded_library"]
    rows = (
        sp.ReadContent(pacbio.acquired_roles[0], "variable",
                       "PacBio cDNA observations used for circular consensus", sp.READ_USES["include"]),
        sp.ReadContent(ont.acquired_roles[0], "variable",
                       "PromethION basecalled cDNA strand", sp.READ_USES["include"]),
    )
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        info("PacBio polymerase reads supply repeated cDNA observations for circular consensus. "
             "PromethION basecalls individual cDNA strands. Each independent mouse preparation "
             "uses exon probes to enrich cDNA carrying 10x cell barcodes and UMIs. "
             "Read spans vary, and native identifier widths and positions remain open."),
        panel(representative_strand(graph.materials["pb_supernatant"], "daughter", "Selected LAP-CAP cDNA"),
              caption="Regional cDNA upstream of platform-specific adapters. Identifier positions are schematic."),
        '<h2>From barcoded 10x cDNA to exon-enriched cDNA</h2>',
        retained_lap_cap(graph),
        '<details><summary>PacBio and PromethION read assignments</summary>',
        sp.read_spec_table(rows, "PacBio and Nanopore libraries come from separate preparations."), '</details>',
        '<details><summary>PacBio SMRTbell library from the PacBio experiment</summary>',
        sequencing_limitation(pacbio),
        workflow_panel(workflow_from_protocol_graph(graph, "pacbio_library", stop_steps={"sample_pac"})),
        '</details>',
        '<details><summary>PromethION library from the independent Nanopore experiment</summary>',
        sequencing_limitation(ont),
        workflow_panel(workflow_from_protocol_graph(graph, "ont_loaded_library", stop_steps={"sample_ont"})),
        '</details>',
        '<details><summary>Full independent LAP-CAP preparations and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Partial Read 1 and Partial TSO primer orders</summary><seq>',
        *oligo_rows(M.oligos()), '</seq></details>',
        '<details><summary>Separate platform preparations and historical kit scope</summary>',
        info(M.CAVEAT), info(M.LIMIT),
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
