#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import oligo_rows
from chemdraw import MolecularState, Scene, Workflow, duplex_rows, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, WorkflowSection, assemble_page

OUT = HERE.parent / "raisin-rna-seq.html"


def library_rows(library):
    unknown = tuple(s.name + "'" for s in library if s.is_role_token())
    return duplex_rows(library, label="library", unpaired=unknown)


def retained_route(graph, final_rows):
    purified = graph.materials["purified_rna"].state
    transcript = purified.strands["exteriorRNA"]
    rna = Scene()
    rna.strand("associated RNA", transcript.segs, label=transcript.label)
    workflow = Workflow(MolecularState("Representative RNA recovered from a sorted RAISIN well",
                                       tuple(rna.rows())), track_graph=False)
    switched = graph.materials["switched"].chemical_state
    copied = Scene()
    copied.strand("first-strand cDNA", tuple(switched),
                  label="Inferred template-switched cDNA", mod3="OH")
    workflow.react("Copy polyadenylated RNA and add the SMART handle",
                   copied.rows(), name="Representative template-switched cDNA",
                   note="The oligo(dT) primer starts copying the transcript. The locked oligo is present "
                        "during reverse transcription and supplies the opposite handle by template switching.")
    amplified = graph.materials["amplified"]
    workflow.react("Amplify the recovered transcript cDNA", amplified.state.rows(),
                   name="Representative full-length SMART duplex",
                   note="After the first complementary copy, one primer can bind the two opposing SMART handles.")
    tagged = graph.materials["tagged"]
    workflow.react("Transfer the Nextera XT arms to the cDNA fragment",
                   tagged.state.rows(), name="Representative strand-transfer product",
                   note="One mosaic-end-bearing arm transfers to each of the two opposite 5′ ends. The selected fragment has two nine-base gaps.")
    filled = graph.materials["gap_filled"]
    workflow.react("Fill the two recessed 3′ ends in the initial extension",
                   filled.state.rows(), name="Candidate gap-filled cDNA fragment",
                   note="The Nextera XT reference places this extension before PCR cycling.")
    workflow.react("Amplify with the custom well-indexing adapters", final_rows,
                   name="Regional library from the indexed plate output",
                   note="The candidate Nextera windows survive amplification. Custom oligo orders and outer library ends remain open.")
    workflow.react("Pool 384 indexed wells for NextSeq 500", final_rows,
                   name="One indexed library represented in the sequencing pool",
                   note="Each library keeps its own well barcode after pooling.")
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    plan = graph.sequencing["submitted_pool"]
    rows = library_rows(plan.library)
    readout = SequencingReadout(
        "submitted_pool", caption=chem.FINAL_CAPTION,
        after_html=("<p>A well barcode identifies one plate library in the pool. The plate pipeline "
                    "demultiplexes the reads and estimates transcript abundance with RSEM.</p>"),
    )
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>The plate workflow captures endogenous nuclear and associated RNA from sorted '
        'RAISIN particles. '
        '<a href="https://doi.org/10.1016/j.cell.2020.08.003">Drokhlyansky et al. (2020)</a>.</p>',
        '<h2>Retained molecular route</h2>',
        '<p>The opening RNA has been recovered from a lysed sorted particle. Nuclear '
        'RNA and the associated transcripts remain distinct populations in the well.</p>',
        retained_route(graph, rows),
        '<details><summary>Full particle sorting, RNA recovery and plate library workup</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        readout.render(graph),
        AnnotationSlot.SEQUENCING,
        '<details><summary>SMART oligo orders and cited plate-method scope</summary>',
        f'<p>{chem.SOURCE}</p>',
        f'<p>{chem.CAVEAT}</p>',
        '<seq>',
        *oligo_rows(chem.oligos()),
        '</seq>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
