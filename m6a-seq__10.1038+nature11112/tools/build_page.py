#!/usr/bin/env python3
"""Build the m6A-seq library workflow and enrichment readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import m6a_seq as M
import seqprimers as sp
from chemdraw import MolecularState, Scene, Workflow, panel, protocol_graph_panels, workflow_panel
from page import head, info

OUT = HERE.parent / "m6a-seq.html"


def library_strand(graph):
    daughter = graph.materials["ip_loaded_library"].state.strands["PCR daughter"]
    display = Scene()
    display.strand("library copy", daughter.segs, label=daughter.label)
    return tuple(display.rows())


def retained_ip(graph):
    materials = graph.materials
    route = Workflow(MolecularState("Poly(A)-selected RNA", tuple(materials["poly_a_rna"].state.rows())),
                     track_graph=False)
    for action, product, explanation in (
        ("Fragment the poly(A)-selected RNA", "fragments",
         "Reserve part of this RNA as the matched input before antibody capture."),
        ("Capture methylated RNA fragments", "bound",
         "Anti-m6A antibody binds the RNA, and Protein A beads retain those complexes."),
        ("Elute the antibody-enriched RNA", "enriched",
         "Free m6A competes with the bound RNA. The eluate continues to library preparation."),
        ("INFERRED — make double-stranded cDNA", "ip_second_strand_product",
         "The historical kit reference uses random-primed first-strand synthesis "
         "followed by second-strand synthesis."),
        ("INFERRED — blunt and dA-tail the cDNA", "ip_da_tail_product",
         "End repair precedes addition of one 3′ dA to each end."),
        ("INFERRED — ligate adapters and select the cDNA band", "ip_gel_selection_kept",
         "The guide's adapter dT pairs with a cDNA dA. This diagram assigns only one local junction."),
    ):
        material = materials[product]
        route.react(action, material.state.rows(), name=material.label, note=explanation)
    route.react("INFERRED — amplify the gel-selected cDNA", library_strand(graph),
                name="Representative first PCR copy",
                note="The reference PE primer contact spans the adapter junction. The opposite "
                     "junction and native library primer assignments remain open.")
    return workflow_panel(route)


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    return "\n".join((
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        info("The documented GAIIx read is a 36-base cDNA sequence from either the antibody IP "
             "or the separately prepared matched input. Coverage analysis extends alignments "
             "to 100 bases in silico to compare RNA-fragment enrichment."),
        info(M.SEQUENCING_UNAVAILABLE),
        panel(library_strand(graph),
              caption="INFERRED — representative first PCR copy from the historical kit reference used to explain both preparations"),
        '<h2>From fragmented poly(A) RNA to separate IP and input libraries</h2>',
        info("Fragmented RNA supplies two aliquots. One proceeds directly to library "
             "preparation as the matched input. The other undergoes m6A antibody capture "
             "and competitive elution. The IP-derived route below illustrates the historical "
             "kit reference for both separately prepared cDNA libraries."),
        retained_ip(graph),
        '<details><summary>Read assignment and coverage handling</summary>',
        sp.read_spec_table(M.READ_SPECS), '</details>',
        '<details><summary>Full IP and independent matched-input preparation</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Historical library kit and sequencing platform scope</summary>',
        info(M.CAVEAT), info(M.SEQUENCING_ENDING), '</details>',
        '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
