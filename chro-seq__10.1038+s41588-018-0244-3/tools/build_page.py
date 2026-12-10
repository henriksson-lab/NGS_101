#!/usr/bin/env python3
"""Build the Jurkat ChRO-seq readout and retained library route."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import MolecularState, Workflow, panel, protocol_graph_panels, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "chro-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    terminal = "jurkat_submitted_library"
    deposits = " and ".join(f'<a href="https://www.ebi.ac.uk/ena/browser/view/{run}">{run}</a>'
                           for run in M.JURKAT_RUN_SAMPLES)
    start = graph.materials["first_rna"]
    route = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, action, note in (
        ("ligated3", "VRA3 joins the RNA 3′ end",
         "The selected fragment retains its labelled run-on end. The VRA3 order follows the cited PRO-seq method."),
        ("phosphorylated", "The RNA 5′ end gains a phosphate",
         "The selected VRA3-bearing RNA survives another streptavidin recovery and 5′ end preparation."),
        ("ligated5", "VRA5 joins the phosphorylated RNA 5′ end",
         "The independent Jurkat read samples support this 5′ adapter-derived interval."),
        ("cdna", "Reverse transcription copies the RNA and its adapter intervals",
         "The third streptavidin recovery provides the template. The selected RT primer order remains unresolved."),
        ("library", "Q5 amplification makes the sequencing duplex",
         "The cDNA copy and its reciprocal strand retain both adapter-derived intervals."),
    ):
        output = graph.materials[key]
        route.react(action, output.state.rows(), name=output.label, note=note)
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>In the selected Jurkat libraries, <strong>Read 1</strong> covers the nascent RNA '
        'from the VRA3 side toward VRA5. The mapped read’s 5′ end marks the nascent RNA '
        '3′ end and locates the run-on signal on the genome. '
        'Separate index acquisition remains unassigned.</p>',
        panel(graph.materials[terminal].state.rows(), cls="long", caption=M.FINAL_CAPTION),
        f'<p>The two Jurkat NextSeq 500 deposits describe one genomic read in a '
        f'{M.JURKAT_SPOT_LENGTH}-base spot. The observed read-through supports the '
        'VRA5-derived interval. VRA3 follows the cited PRO-seq preparation. The '
        '<a href="#predecessor-oligos">TruSeq reference</a> shows the compatible P5/P7 '
        'arms and RT/PCR contacts. The Jurkat primer orders, index and run cycles remain open.</p>',
        '<h2>From the recovered RNA 3′ end to a sequencing duplex</h2>',
        '<p>The recovered fragment carries biotin incorporated near the nascent RNA 3′ end. '
        'Streptavidin recovery keeps this labelled region in the selected material.</p>',
        workflow_panel(route),
        '<details><summary>Run-on, streptavidin recoveries and full library preparation</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Jurkat runs and sample-specific molecule identifiers</summary>',
        sp.read_spec_table(M.READ_SPECS),
        f'<p>Jurkat runs {deposits}.</p>',
        info(graph.sequencing[terminal].limitation), AnnotationSlot.SEQUENCING, '</details>',
        '<details id="predecessor-oligos"><summary>Predecessor oligos and alternate primer contacts</summary>',
        info(M.CAVEAT), AnnotationSlot.AFTER_WORKFLOW,
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
