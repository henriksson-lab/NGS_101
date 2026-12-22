#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from chemdraw import MolecularState, Workflow, workflow_from_protocol_graph, workflow_panel
from model_completeness import markup as completeness_markup
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, assemble_page

OUT = HERE.parent / "find-seq.html"


def retained_route(graph):
    start = graph.materials["recover_sorted_out"]
    workflow = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for endpoint, title, note in (
        ("wta_product", "Amplify the matrix-bound transcriptome cDNA",
         "The Smart-seq3 whole-transcriptome reaction makes free daughter DNA. "
         "Template-switched cDNA carries the eight-base UMI."),
        ("wta_cleanup_retained", "Recover the amplified cDNA",
         "Two AMPure XP recoveries carry the free cDNA into tagmentation. "
         "A separate aliquot from a sampled well supplies a Bioanalyzer size trace."),
        ("xt_tagged", "Tagment the astrocyte cDNA",
         "The terminal fragment keeps the PCR-installed S5 arm and UMI. The internal "
         "fragment has compatible S5 and S7 strands installed during tagmentation."),
        ("xt_filled", "Copy across the transfer junctions",
         "The first extension in the index PCR supplies complete opposing primer sites."),
        ("xt_indexed", "Add indexed P5 and P7 ends",
         "Indexing supplies both distal ends to each retained fragment class."),
        ("library", "Recover the indexed cDNA",
         "For the 2023 astrocyte study, pooled indexed wells were recovered with 0.9× "
         "AMPure XP. The 2024 protocol refers to the kit instructions for cleanup."),
    ):
        material = graph.materials[endpoint]
        workflow.react(title, material.state.rows(), name=material.label, note=note)
    return workflow_panel(workflow, cls="long")


def historical_reads(read1, use):
    return (
        SourceRead("Read 1", 150, read1, use),
        SourceRead("Index 1 (i7)", "Unassigned", "10-base sample-index word", "demultiplex"),
        SourceRead("Index 2 (i5)", "Unassigned", "10-base sample-index word", "demultiplex"),
        SourceRead("Read 2", 150, "Opposite transcript-cDNA mate", "include"),
    )


def render_page():
    graph = chem.protocol_graph().require_publishable()
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true" '
        f'data-check-reaction-output-sequence="true"><h1>{chem.TITLE}</h1>',
        '<p>Read the transcriptomes of individually selected mouse astrocytes with the '
        'single-cell Smart-seq3 branch of FIND-seq.</p>',
        '<h2>Retained molecular route</h2>',
        '<p>The walkthrough starts with transcriptome cDNA from a sorted cell. '
        'The fluorescence signal used to select the cell is a separate measurement.</p>',
        retained_route(graph),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<p>Clark et al. report two paired 150-base NextSeq runs with 10-base dual indexes '
        'for the single-cell mouse astrocyte libraries. Exact i5 and i7 cycle schedules '
        'remain open.</p>',
        SequencingReadout(
            "tso_library",
            caption="Inferred compatible 2023 astrocyte library fragment retaining the template-switch end",
            reads=historical_reads("Template-switch tag, eight-base UMI and transcript sequence",
                                   "extract_then_include"),
        ).render_library(graph),
        SequencingReadout(
            "internal_library",
            caption="Inferred compatible internal cDNA fragment from the same library",
            reads=historical_reads("Transcript sequence", "include"),
        ).render_library(graph),
        '</section>', AnnotationSlot.SEQUENCING,
        '<details><summary>Post-selection transcriptome library workup</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "library", stop_steps={"recover_sorted"}), cls="long"),
        '</details>',
        '<details><summary>2024 method scope and downstream primer contact</summary>',
        completeness_markup(graph),
        f'<p>{chem.SOURCE}</p>',
        f'<p>{chem.CAVEAT}</p>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></div>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
