#!/usr/bin/env python3
"""Build the m6A-seq library workflow and enrichment readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import m6a_seq as M
from chemdraw import MolecularState, Workflow, protocol_graph_panels, workflow_panel
from page import head, info
from protocol_views import SequencingReadout

OUT = HERE.parent / "m6a-seq.html"


def retained_ip(graph):
    materials = graph.materials
    route = Workflow(MolecularState("DNase-treated HepG2 total RNA", tuple(materials["rna"].state.rows())),
                     track_graph=False)
    for action, product, explanation in (
        ("Capture polyadenylated RNA", "bound_polya",
         "Poly(A) tails pair with oligo(dT) on the GenElute beads."),
        ("Recover the polyadenylated RNA", "poly_a_rna",
         "Elution releases the bead-bound RNA for fragmentation."),
        ("Fragment the poly(A)-selected RNA", "fragments",
         "Reserve part of this RNA as the matched input before antibody capture."),
        ("Capture methylated RNA fragments", "bound",
         "Anti-m6A antibody binds the RNA, and Protein A beads retain those complexes."),
        ("Elute the antibody-enriched RNA", "enriched",
         "Free m6A competes with the bound RNA. The eluate continues to library preparation."),
        ("Make double-stranded cDNA", "ip_second_strand_product",
         "The historical kit reference uses random-primed first-strand synthesis "
         "followed by second-strand synthesis."),
        ("Blunt and dA-tail the cDNA", "ip_da_tail_product",
         "End repair precedes addition of one 3′ dA to each end."),
        ("Ligate PE adapters and select the cDNA band", "ip_gel_selection_kept",
         "An adapter 3′ dT pairs with each cDNA dA. Both ligated strands retain "
         "the adapter arms that support PCR."),
        ("Amplify with PE primers 1.0 and 2.0", "ip_amplified_cdna",
         "Successive copies add the complete P5 and P7 ends. Purification retains "
         "this duplex for the GAIIx run."),
    ):
        material = materials[product]
        if material.inferred:
            action = "INFERRED — " + action
        route.react(action, material.state.rows(), name=material.label, note=explanation)
    return workflow_panel(route)


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    return "\n".join((
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2>From fragmented poly(A) RNA to separate IP and input libraries</h2>',
        info("Fragmented HepG2 RNA supplies two aliquots. One proceeds directly to library "
             "preparation as the matched input. The other undergoes m6A antibody capture "
             "and competitive elution. The IP-derived route below illustrates the historical "
             "library chemistry for both separately prepared cDNA libraries."),
        retained_ip(graph),
        SequencingReadout(
            "ip_loaded_library",
            note="The 2012 study sequenced the antibody IP and the matched input separately. "
                 "Both are represented using the PE oligos specified for kit box 1004814. Read 1 "
                 "starts next to the RNA-derived insert in this reference.",
            caption="Inferred PE ends for both HepG2 libraries prepared with kit box 1004814",
        ).render(graph),
        '<details><summary>Full IP and independent matched-input preparation</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Historical library kit and sequencing platform scope</summary>',
        info(M.CAVEAT), '</details>',
        '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
