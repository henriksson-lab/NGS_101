#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import pro_cap as chem
from chemdraw import MolecularState, Workflow, duplex_rows, panel, protocol_graph_panels, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page
from seqprimers import read_spec_table

OUT = HERE.parent / "pro-cap.html"


def retained_cap_library(graph):
    materials = graph.materials
    initial = MolecularState("Biotin-enriched nascent RNA", tuple(materials["enriched_runon"].state.rows()))
    route = Workflow(initial, track_graph=False)
    for action, product, explanation in (
        ("Ligate the 3′ adapter and recover biotin-labelled RNA", "enriched_three_prime_ligated_rna",
         "The native 5′ boundary is preserved because the original run-on branch omits fragmentation."),
        ("Block uncapped 5′ ends, then remove the cap", "cap_selected_rna",
         "Antarctic phosphatase removes exposed phosphates. TAP leaves a 5′ monophosphate "
         "on the cap-origin RNA; uncapped 5′-OH RNA may remain in the mixture."),
        ("Ligate the 5′ adapter and enrich again for biotin", "enriched_five_prime_ligated_rna",
         "The adapter 3′ hydroxyl joins the exposed RNA 5′ phosphate. "
         "Streptavidin selects the run-on label."),
        ("Copy the adapter-bearing RNA", "cdna",
         "The selected first strand carries the complementary copy of the RNA 5′ adapter."),
    ):
        material = materials[product]
        route.react(action, material.state.rows(), name=material.label, note=explanation)
    final = materials["purified_library"].state
    route.react("Amplify the retained RT product and PAGE-purify the library",
                duplex_rows(final, unpaired=tuple(part.name + "'" for part in final if part.is_role_token())),
                name="PRO-cap initiation library",
                note="A separate trial sets the PCR cycle count. Excess RT primer supplies one "
                     "production primer. The occupied contacts remain open.")
    return workflow_panel(route)


def render_page():
    graph = chem.protocol_graph().require_publishable()
    library = graph.sequencing["purified_library"].library
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    parts = [
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Map native transcription starts from capped Drosophila run-on RNA. '
        '<a href="https://doi.org/10.1126/science.1229386">Kwak et al. (2013)</a>.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p><strong>Read 1</strong> maps in the nascent RNA’s sense orientation. '
        'Its aligned 5′ end reports the initiation coordinate. '
        'Acquired cycles, loaded primers and index acquisition remain open.</p>',
        panel(duplex_rows(library, label="library", unpaired=unpaired),
              cls="long", caption=chem.FINAL_CAPTION),
        AnnotationSlot.SEQUENCING,
        '<p>The shared GEO record lists reverse complementation and fragmentation. '
        'The original PRO-cap-specific instructions govern the orientation and retained route shown here.</p>',
        '<h2>From capped run-on RNA to the initiation library</h2>',
        retained_cap_library(graph),
        '<details><summary>Historical acquisition and read processing</summary>',
        '<p>The defining study names Genome Analyzer 2 and HiSeq 2000.</p>',
        read_spec_table(chem.READ_SPECS, chem.READ_SPECS_NOTE),
        '</details>',
        '<details><summary>Full run-on, cap selection and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Historical kit candidates and separate later PRO-cap references</summary>',
        f'<p>{chem.SOURCE}</p>',
        f'<p>{chem.CAVEAT}</p>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></div>',
    ]
    return assemble_page(graph, parts, collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
