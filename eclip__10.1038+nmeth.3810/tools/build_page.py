#!/usr/bin/env python3
"""Build the eCLIP workflow and sequencing readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import eclip as M
import seqprimers as sp
from chemdraw import MolecularState, Workflow, duplex_rows, panel, protocol_graph_panels, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page, sequencing_limitation

OUT = HERE.parent / "eclip.html"


def retained_library(graph):
    materials = graph.materials
    route = Workflow(MolecularState("Selected on-bead RNA fragment",
                                    tuple(materials["repaired"].state.rows())),
                     track_graph=False)
    route.react("Ligate the barcoded RNA adapter to the 3′ hydroxyl",
                materials["adapter_rna"].state, name="RNA with a 3′ adapter",
                note="UV crosslinking, RNase trimming and RBP immunoprecipitation select the input. "
                     "FastAP and PNK prepare the RNA end. The diagram shows one member of the adapter pair.")
    route.react("Select complexes and copy the released RNA", materials["clean_cdna"].state.rows(),
                name="Recovered first-strand cDNA",
                note="Excise the membrane from the RBP band to 75 kDa above it. Proteinase K "
                     "releases RNA with a peptide remnant that can stop RT. Recover both cDNA classes after RNA hydrolysis.")
    route.react("Ligate the N10 cDNA adapter", materials["dual_adapter"].state.rows(),
                name="Dual-adapter cDNA",
                note="The 5′-phosphorylated rand103Tr3 oligo joins each selected cDNA 3′ end.")
    route.react("Copy both ends in the indexing PCR", duplex_rows(materials["amplified"].state),
                name="Indexed eCLIP library",
                note="D701 first copies from the new cDNA adapter. D501 then copies the D701 "
                     "strand via its AR17-derived arm. The diagram uses one SOP index pair.")
    route.react("Recover the 175–350 bp library fraction", duplex_rows(materials["library_gel_slice"].state),
                name="Size-selected library",
                note="Agarose selection determines which products continue to gel extraction and sequencing.")
    return workflow_panel(route)


def render(protocol) -> str:
    graph = protocol.protocol_graph().require_publishable()
    plan, = graph.sequencing.values()
    unpaired = tuple(s.name + "'" for s in plan.library if s.is_role_token())
    return assemble_page(graph, (
        head(protocol.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{protocol.TITLE}</h1>', info(protocol.SOURCE),
        f'<p class="research-notes"><a href="{protocol.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        info("Read 1 starts with five random bases and the reverse complement of the seven-base "
             "RNA-adapter barcode. Read 2 starts with the cDNA-adapter randomer and maps the "
             "RNA 5′ end near the crosslink. Both mates support duplicate removal and Read 2 "
             "supports cluster calling. The diagram shows the original N10 paired 55-base design. "
             "The N5 design uses paired 50-base reads. D5 and D7 are PCR indexes; neither the paper nor the SOP reports index-read cycles."),
        panel(duplex_rows(plan.library, label="library", unpaired=unpaired), cls="long", caption=protocol.FINAL_CAPTION),
        '<h2>From a crosslinked RNA fragment to indexed cDNA</h2>',
        info("The published RNA-length equivalents for the 75 kDa membrane window differ. "
             "The diagram follows that protein-mass window and uses the listed rand103Tr3 "
             "oligo at the cDNA 3′ end despite the supplement’s differing step label."),
        retained_library(graph),
        '<details><summary>Read assignments, index limits and archive comparison</summary>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              plan.read_uses, plan.acquired_roles,
                              unassigned_roles=plan.unassigned_roles),
        info(protocol.SEQUENCING_INTRO), sequencing_limitation(plan), '</details>',
        '<details><summary>Full eCLIP preparation, separate controls and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Membrane cut and cDNA adapter source discrepancies</summary>',
        AnnotationSlot.INTRO, '</details>',
        '<details><summary>RNA adapter pair and sample index examples</summary>',
        info(protocol.CAVEAT), '</details>',
        '<details><summary>Sequencing primer contacts</summary>',
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   show_read_content=False),
        '</details>',
        '<details><summary>Founding PCR extension views</summary>',
        *(f'<h3>{title}</h3>{markup}' for title, markup in protocol.TOPOLOGY_PANELS),
        '</details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(M), encoding="utf-8")
    print(f"wrote {OUT}")
