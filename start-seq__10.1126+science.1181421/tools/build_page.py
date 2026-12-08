#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from chemdraw import MolecularState, Workflow, duplex_rows, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page
from seqprimers import read_spec_table

OUT = HERE.parent / "start-seq.html"


def retained_five_prime_library(graph):
    materials = graph.materials
    initial = MolecularState("Cap-enriched short RNA", tuple(materials["five_cap_enriched"].state.rows()))
    route = Workflow(initial, track_graph=False)
    for action, product, explanation in (
        ("Ligate the 3′ linker and recover the product from the gel", "five_clean_linked3",
         "The selected RNA enters from the 25–100-nt fraction after polyphosphatase and Terminator treatment."),
        ("Expose the capped 5′ end for linker ligation", "five_decapped",
         "Alkaline phosphatase precedes TAP. TAP exposes the 5′ monophosphate of the capped class."),
        ("Ligate the standard 5′ linker", "five_linked5",
         "The inferred linker body comes from the historical standard Illumina stock."),
        ("Copy the adapter-bearing RNA", "five_cdna",
         "The first strand is complementary to the RNA. The copied 5′ linker sits at its 3′ side."),
    ):
        material = materials[product]
        route.react(action, material.state.rows(), name=material.label, note=explanation)
    final = materials["five_library_recovered"].state
    route.react("Amplify and recover the 5′-read library",
                duplex_rows(final, unpaired=tuple(part.name + "'" for part in final if part.is_role_token())),
                name="Recovered 5′-read library",
                note="The standard kit reference includes PAGE recovery. "
                     "Native assay primers and both occupied PCR contacts remain open.")
    return workflow_panel(route)


def render_page():
    graph = chem.protocol_graph().require_publishable()
    five = graph.sequencing["five_loaded_library"].library
    three = graph.sequencing["three_loaded_library"].library
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Map initiation and promoter-proximal pausing from the ends of short capped nuclear RNAs. '
        '<a href="https://doi.org/10.1126/science.1181421">Nechaev et al. (2010)</a>.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Read 1 runs from the RNA 5′ end toward the 3′ end in the single-end initiation library. '
        'In the separate single-end pausing library, it starts at the RNA 3′ end and reads '
        'toward the 5′ end. Both displayed deposits use untreated '
        'Drosophila S2 cells. Analysis trimmed reads to 26 bases. Acquired cycles, primers and '
        'index acquisition remain open.</p>',
        panel(duplex_rows(five, label='library',
                          unpaired=tuple(segment.name + "'" for segment in five
                                         if segment.is_role_token())), cls='long',
              caption="5′-end library from untreated Drosophila cells (GSM463298). "
                      "The standard 5′ linker body is inferred."),
        AnnotationSlot.SEQUENCING,
        '<h2>From cap-enriched RNA to the 5′-end library</h2>',
        retained_five_prime_library(graph),
        '<details><summary>Independent 3′-end library for the pausing readout</summary>',
        panel(duplex_rows(three, label='library',
                          unpaired=tuple(segment.name + "'" for segment in three
                                         if segment.is_role_token())), cls='long',
              caption="3′-end library from untreated Drosophila cells (GSM463299). "
                      "The custom linker and primer roles are retained with their sequences open."),
        workflow_panel(workflow_from_protocol_graph(
            graph, "three_library", stop_steps={"three_digest_uncapped"}), cls="long"),
        '</details>',
        '<details><summary>Read lengths and processing for both preparations</summary>',
        read_spec_table(chem.READ_SPECS),
        '</details>',
        '<details><summary>Full preparation and material outcomes for both libraries</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Historical kit evidence and separate primer contacts</summary>',
        f'<p>{chem.SOURCE}</p>',
        f'<p>{chem.CAVEAT}</p>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
