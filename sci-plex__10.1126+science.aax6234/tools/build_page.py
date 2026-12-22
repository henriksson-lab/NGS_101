#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

from batch_page import oligo_rows
from chemdraw import MolecularState, Workflow, panel, workflow_panel
from page import head
from protocol_views import SequencingReadout, SourceRead, WorkflowSection, assemble_page
import sci_plex as chem
import seqprimers as sp

OUT = HERE.parent / "sci-plex.html"


def retained_route(graph):
    start = graph.materials["hashed_nuclei"]
    workflow = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for endpoint, label, note in (
        ("first_index_copies", "Copy transcripts and the separate DNA hash",
         "The RT primer contributes the UMI and RT well barcode to each copy. In the illustrated hash register "
         "one anchored primer base and nine copied bases carry the 10-base hash."),
        ("second_round_wells", "Pool and sort nuclei into second-round wells",
         "Each copy keeps its RT index as the nuclei acquire a second well assignment."),
        ("pilot_duplexes", "Copy the complementary strands",
         "The hash duplex already carries the S7 and mosaic-end regions of its ordered hash."),
        ("pilot_tagged_duplexes", "Tagment duplex DNA with custom TDE1",
         "A compatible transcript fragment acquires S7 at the distal cut. An intact hash duplex can "
         "carry its original S7 region into PCR."),
        ("pilot_filled_duplexes", "Fill the transcript’s staggered end",
         "After the stopped tagmentation mixture is purified into the PCR plate, the initial extension "
         "can copy S7 across the recessed transcript end."),
        ("indexed_pilot_well", "Add flow-cell arms and the paired PCR-well indexes",
         "The P5 primer binds the copied RT handle. The P7 primer uses the tagged transcript arm "
         "or the intact hash’s own arm."),
        ("library", "Recover the pooled libraries",
         "Concentration and bead cleanup retain the indexed transcript and hash duplexes for the same run."),
    ):
        output = graph.materials[endpoint]
        workflow.react(label, output.state.rows(), name=output.label, note=note)
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph()
    transcript = sp.diagram(chem.final_library("transcript"), chem.SEQ_PRIMERS,
                            caption="Inferred S7-tagged transcript library",
                            short_labels=True, label_segments=True)
    lengths = chem.READ_LENGTHS
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true"><h1>{chem.TITLE}</h1>',
        '<p>The two-level human–mouse pilot uses DNA hashes to identify the sample of origin. '
        'Separate transcript and hash molecules carry the same RT-well and PCR-well indexes. '
        '<a href="https://doi.org/10.1126/science.aax6234">Srivatsan et al. (2020)</a>.</p>',
        '<h2>Retained molecular route</h2>',
        retained_route(graph),
        SequencingReadout(
            "library", caption="Inferred library from an intact ordered hash, sciPlex_0 example",
            note="The pilot used one NextSeq 500 run configuration for both molecular classes. "
                 "The figure shows compatible contacts and two representative products.",
            reads=(
                SourceRead("Read 1", lengths["Read 1"], "8-base UMI, then 10-base RT well barcode", "extract"),
                SourceRead("Index 1 (i7)", lengths["Index 1 (i7)"], "First component of the PCR-well index pair", "demultiplex"),
                SourceRead("Index 2 (i5)", lengths["Index 2 (i5)"], "Second component of the PCR-well index pair", "demultiplex"),
                SourceRead("Read 2", lengths["Read 2"],
                           "Endogenous transcript cDNA or the separate hash starting with its 10-base barcode",
                           "extract_then_include"),
            ),
            after_html=transcript,
        ),
        '<details><summary>Full nuclear preparation, cleanup and material outcomes</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Hash capture register, oligo orders and source limits</summary>',
        panel(chem.hash_capture_scene().rows(), caption="Inferred anchored dT30 contact on the ordered hash"),
        '<seq>',
        *oligo_rows(chem.oligos()),
        '</seq>',
        '<p>The published hash assignment checks Read 2 bases 1–10 against the hash panel and '
        'looks for poly(A) at bases 12–16. In the released parser the poly(A) check spans bases 12–15. '
        'The sciPlex_0 order is illustrative. The deployed RT and PCR index members, exact stored '
        'custom TDE1 strands and the selected transcript cut remain open.</p>',
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
