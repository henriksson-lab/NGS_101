#!/usr/bin/env python3
"""Build the CapTrap-seq readout and retained molecular workflow."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import Workflow, duplex_rows, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations, sequencing_limitation

OUT = HERE.parent / "captrap-seq.html"


def retained_cdna(graph):
    materials = graph.materials
    initial = workflow_from_protocol_graph(graph, "rna").initial
    route = Workflow(initial, track_graph=False)
    for action, product, explanation in (
        ("Prime at poly(A) and capture cap-complete hybrids", "captured_hybrids",
         "Periodate and biotin hydrazide label RNA diols. RNase removes unprotected RNA "
         "before streptavidin captures hybrids that protect the RNA cap."),
        ("Release first-strand cDNA", "released_cdna",
         "Pool the two heat releases and digest the original RNA before recovering cDNA."),
        ("Ligate the cap-side linker", "five_linked_cdna",
         "The 5′ linker joins the 3′ end of the first-strand cDNA."),
        ("Ligate the poly(A)-side linker", "doubly_linked_cdna",
         "The 3′ linker joins the 5′ end of the anchored oligo(dT) primer."),
    ):
        material = materials[product]
        route.react(action, material.state.rows(), name=material.label, note=explanation)
    route.react("Process linker upper strands and synthesize the UMI-tagged second strand",
                duplex_rows(materials["ds_cdna"].state), name="UMI-tagged cDNA duplex",
                note="SAP and USER leave the lower handles available. The UMI8 primer "
                     "binds the cap-side handle and contributes the eight-base UMI.")
    route.react("Amplify the handled cDNA by LA-PCR", duplex_rows(materials["enriched_cdna"].state),
                name="Shared cDNA before platform allocation",
                note="Each independently amplified aliquot contributes to the purified pool.")
    return workflow_panel(route)


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    ont = graph.sequencing["loaded_ont_library"]
    pacbio = graph.sequencing["loaded_pacbio_library"]
    readout = sp.read_spec_table((
        sp.ReadContent(ont.acquired_roles[0], "not fixed",
                       "Basecalled transcript cDNA from MinION R9.4", sp.READ_USES["include"]),
        sp.ReadContent(pacbio.acquired_roles[0], "not fixed",
                       "SMRTbell cDNA from Sequel I or II", sp.READ_USES["include"]),
    ), "The two platforms use separately prepared aliquots of the shared LA-PCR cDNA.")
    parts = [head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
             f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
             f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
             '<h2 id="sequencing-readout">Sequencing readout</h2>',
             info("MinION R9.4 reads a strand of transcript cDNA. Sequel I or II polymerase "
                  "reads traverse the same kind of cDNA insert within a SMRTbell. The shared "
                  "cDNA has an eight-base UMI next to the cap-derived linker. The ONT adapter strands "
                  "(Dorado LSK109 templates) and SMRTbell hairpin are standard vendor parts drawn as inferred; the article "
                  "does not describe the ONT kit end preparation."),
             panel(duplex_rows(graph.materials["enriched_cdna"].state),
                   caption="Shared amplified cDNA before the separate ONT and PacBio library preparations"),
             '<h2>From capped RNA to the shared UMI-tagged cDNA</h2>',
             info("The linker pairing fixes the inferred strand directions. Native cDNA "
                  "terminal bases remain open."),
             retained_cdna(graph),
             '<details><summary>Read assignments for MinION and Sequel</summary>', readout, '</details>',
             '<details><summary>MinION R9.4 adapter-ligation library</summary>',
             sequencing_limitation(ont),
             workflow_panel(workflow_from_protocol_graph(graph, "loaded_ont_library",
                                                        stop_steps={"allocate_platforms"})), '</details>',
             '<details><summary>Sequel I or II SMRTbell library</summary>',
             sequencing_limitation(pacbio),
             workflow_panel(workflow_from_protocol_graph(graph, "loaded_pacbio_library",
                                                        stop_steps={"allocate_platforms"})), '</details>',
             '<details><summary>Full cap trapping, cDNA recovery and material outcomes</summary>',
             protocol_graph_panels(graph, collapse_precursors=True), '</details>',
             render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
             '<details><summary>CapTrap-seq oligo orders</summary><seq>',
             *oligo_rows(M.oligos()), '</seq></details>',
             '<details><summary>MinION and Sequel library preparation provenance</summary>',
             info(M.SEQUENCING_ENDING), '</details>', '</div>']
    return "\n".join(parts)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
