#!/usr/bin/env python3
"""Build native RAGE-seq library paths and source-qualified readouts."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

from batch_page import oligo_rows
from chemdraw import Construct, MolecularState, Workflow, panel, strand_row, workflow_panel
import chem as M
from page import head, info
from protocol_views import HandoffSection, SequencingReadout, SourceRead, WorkflowSection, assemble_page
import seqprimers as sp

OUT = HERE.parent / "rage-seq.html"


def route(graph, start, reactions):
    input_material = graph.materials[start]
    workflow = Workflow(MolecularState(input_material.label, tuple(input_material.state.rows())),
                        track_graph=False)
    for endpoint, label, note in reactions:
        material = graph.materials[endpoint]
        state = material.state
        rows = [strand_row(state)] if isinstance(state, Construct) else state.rows()
        workflow.react(label, rows, name=material.label, note=note)
    return workflow_panel(workflow, cls="long")


def render() -> str:
    graph = M.protocol_graph()
    receptor = route(graph, "receptor_branch", (
        ("pre_capture_clean", "Amplify and purify the reserved full-length cDNA",
         "The primary lymph-node aliquot retains both end primer sites, the cell barcode and the UMI."),
        ("capture1_captured", "Keep cDNA hybridized to the capture probes",
         "Target-bearing cDNA is enriched during hybridization and bead recovery."),
        ("mid_capture_cleanup_kept", "Copy and recover the first capture products",
         "The cited Roche workup supports PCR from bead-associated cDNA and column recovery. "
         "The study uses its own R1 and TSO primers."),
        ("capture2_captured", "Capture the enriched stock again",
         "A second hybridization and recovery enriches the same target-bearing class."),
        ("post_capture_cleanup_kept", "Amplify and recover the retained full-length cDNA",
         "The inferred silica workup retains the R1 and TSO sites, cell barcode and UMI in the eluate for end preparation."),
        ("lsk108_end_cleanup_kept", "Prepare ends for the motor adapter",
         "A compatible SQK-LSK108 preparation supports end repair, dA tailing and recovery."),
        ("long_loaded", "Ligate AMX1D and deliver the recovered cDNA to the flow cell",
         "The inferred setup has two priming-port additions and a separate SpotON sample load. "
         "Both cDNA ends receive the inferred AMX1D AATGT start, arm and dT; ONT does not publish the motor protein or leader."),
    ))
    expression = route(graph, "expression_branch", (
        ("expression_size_select_kept", "Fragment and select the expression cDNA",
         "The selected fragment retains the partial Read 1 handle, cell barcode and UMI."),
        ("expression_ligated", "Ligate the PN-220026 Read 2 arm",
         "The complementary dT and dA ends align at the cut opposite the barcode-bearing side."),
        ("expression_indexed", "Add flow-cell arms and the sample index",
         "The 10x reference primers copy from partial Read 1 and the ligated Read 2 arm. "
         "Reciprocal extension retains both ends."),
        ("expression_loaded", "Recover the indexed expression library",
         "The selected duplex retains P5, P7 and the physical i7 window after size selection."),
    ))
    short_readout = SequencingReadout(
        "expression_loaded", caption="Compatible Chromium 3′ v2 expression duplex",
        note="The guide supports both read-entry contacts "
             "and one physical i7 window. Acquired mate and index lengths remain open.",
        reads=(SourceRead("Read 1", None, "16-base cell barcode and 10-base UMI", "extract"),
               SourceRead("Read 2", None, "Transcript sequence", "include")),
    )
    long_read = graph.materials["long_loaded"]
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        '<h2>Retained molecular routes</h2>',
        '<h3>Long-read receptor library</h3>', receptor,
        '<h3>Matched expression library</h3>', expression,
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<h3>Long-read receptor library</h3>',
        panel(long_read.state.rows(omit=("background",)),
              caption="INFERRED — one AMX1D orientation. The read strand runs from the AMX1D AATGT start (ONT Dorado LSK109 template) through the arm and dT, inferred from read starts in ERR3268990, to the cDNA 3′ dA. The motor proteins and leaders, which ONT does not publish, are shown as separate rows."),
        sp.read_spec_table((sp.read_spec("Sequencing output", None,
                                        "GridION 1D receptor cDNA with a 16-base cell barcode and 10-base UMI",
                                        "extract_then_include"),),
                           "The selected lymph-node library uses SQK-LSK108 and FLO-MIN106. "
                           "Processing searches both ends and orientations for the cell barcode "
                           "from the matched expression library."),
        f'<p><a href="{M.ARCHIVED_LONG_LIBRARY}">ENA ERR3268990</a> lists the lymph-node GridION '
        'FASTQ. The Methods identify Albacore 2.2.7. A bounded sample of its first 10,000 reads '
        'shows the AMX1D arm and dT at about one read start in six, followed by either cDNA end. '
        'No read in the sample ends with the complementary adapter strand.</p>',
        '<h3>Matched expression library</h3>',
        '<p>The Methods report NextSeq 500 and 150 bp paired-end. '
        f'<a href="{M.ARCHIVED_EXPRESSION_LIBRARY}">ENA ERR3276429</a> lists NextSeq 550 '
        'for this lymph-node library.</p>',
        short_readout.render_library(graph), '</section>',
        '<details><summary>Full capture, library recovery and material outcomes</summary>',
        WorkflowSection("Complete molecular preparation"), '</details>',
        '<details><summary>Common cDNA input, oligo orders and historical kit scope</summary>',
        HandoffSection(), f'<div class="caveat">{M.CAVEAT}</div><seq>',
        *oligo_rows(M.oligos()), '</seq></details>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
