#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import pro_cap as chem
from chemdraw import MolecularState, Workflow, duplex_rows, protocol_graph_panels, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, assemble_page

OUT = HERE.parent / "pro-cap.html"


def retained_cap_library(graph):
    materials = graph.materials
    initial = MolecularState("Biotin-enriched nascent RNA", tuple(materials["enriched_runon"].state.rows()))
    route = Workflow(initial, track_graph=False)
    for action, product, explanation in (
        ("Ligate the 3′ adapter and recover biotin-labelled RNA", "enriched_three_prime_ligated_rna",
         "The inferred v1.5 adapter ligates to the RNA 3′ hydroxyl. The original PRO-cap branch preserves the native 5′ boundary."),
        ("Dephosphorylate RNA, then remove the cap", "cap_selected_rna",
         "Antarctic phosphatase removes exposed phosphates. TAP leaves a 5′ monophosphate "
         "on the cap-origin RNA; uncapped 5′-OH RNA may remain in the mixture."),
        ("Ligate the 5′ adapter and enrich again for biotin", "enriched_five_prime_ligated_rna",
         "The adapter 3′ hydroxyl joins the exposed RNA 5′ phosphate. "
         "Streptavidin selects the run-on label."),
        ("Copy the adapter-bearing RNA", "cdna",
         "The inferred v1.5 RT primer binds the 3′ adapter and copies through the 5′ RNA adapter."),
    ):
        material = materials[product]
        route.react(action, material.state.rows(), name=material.label, note=explanation)
    final = materials["purified_library"].state
    route.react("Amplify the retained RT product and PAGE-purify the library",
                duplex_rows(final, unpaired=tuple(part.name + "'" for part in final if part.is_role_token())),
                name="PRO-cap initiation library",
                note="A separate trial sets the PCR cycle count. Excess RT primer supplies one "
                     "production primer. The v1.5 contacts and the two library ends are inferred for GSM1032759.")
    return workflow_panel(route)


def render_page():
    graph = chem.protocol_graph().require_publishable()
    parts = [
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Map native transcription starts from capped Drosophila run-on RNA. '
        '<a href="https://doi.org/10.1126/science.1229386">Kwak et al. (2013)</a>.</p>',
        '<p><strong>Inferred Small RNA v1.5 preparation for GSM1032759.</strong> '
        'The sample description names v1.5, and the published Illumina oligos define '
        'the selected adapter and primer assignments.</p>',
        '<h2>From capped run-on RNA to the initiation library</h2>',
        retained_cap_library(graph),
        '<p>The shared GEO record lists reverse complementation and fragmentation. '
        'The original PRO-cap-specific instructions govern the orientation and retained route shown here.</p>',
        '<details><summary>Full run-on, cap selection and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Historical kit candidates and separate later PRO-cap references</summary>',
        f'<p>{chem.SOURCE}</p>',
        f'<p>{chem.CAVEAT}</p>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        SequencingReadout(
            "purified_library", caption=chem.FINAL_CAPTION,
            note="Read 1 maps in the nascent RNA’s sense orientation. Its aligned 5′ end marks "
                 "the initiation site. The v1.5 primer is placed on the inferred amplicon.",
            reads=(SourceRead("Read 1", "unassigned", "Nascent-RNA sense 5′ boundary", "include"),),
        ),
        AnnotationSlot.SEQUENCING,
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></div>',
    ]
    return assemble_page(graph, parts, collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
