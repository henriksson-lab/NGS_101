#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
import seqprimers as sp
from chemdraw import MolecularState, Workflow, panel, workflow_from_protocol_graph, workflow_panel
from model_completeness import markup as completeness_markup
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "find-seq.html"


def retained_route(graph):
    start = graph.materials["recover_sorted_out"]
    workflow = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for endpoint, title, note in (
        ("wta_product", "Amplify the matrix-bound transcriptome cDNA",
         "The Smart-seq3 whole-transcriptome reaction makes free daughter DNA. "
         "Template-switched cDNA carries the eight-base UMI."),
        ("xt_tagged", "Fragment and tag the transcriptome cDNA",
         "The selected host cDNA enters Nextera XT library preparation."),
        ("xt_indexed", "Add the sample indexes",
         "Indexed library fragments retain the transcript sequence. The UMI can be "
         "read from fragments carrying the template-switch end."),
    ):
        material = graph.materials[endpoint]
        workflow.react(title, material.state.rows(), name=material.label, note=note)
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    library = graph.materials["library"].state
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Read the transcriptomes of individually selected mouse astrocytes with the '
        'single-cell Smart-seq3 branch of FIND-seq.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Clark et al. report two paired-end NextSeq runs for the native astrocyte study. '
        'The sample indexes identify libraries. The eight-base UMI in Read 1 identifies '
        'individual captured molecules on reads carrying the template-switch end. '
        '<a href="https://doi.org/10.1038/s41586-022-05613-0">Clark et al. (2023), '
        'scFIND-seq and scFIND-seq analysis</a>.</p>',
        sp.read_spec_table((
            sp.read_spec("Read 1", 150, "Transcript sequence and eight-base UMI where present",
                         "extract_then_include"),
            sp.read_spec("Index 1 (i7)", "unassigned", "10-base sample-index sequence",
                         "demultiplex"),
            sp.read_spec("Index 2 (i5)", "unassigned", "10-base sample-index sequence",
                         "demultiplex"),
            sp.read_spec("Read 2", 150, "Opposite transcript-cDNA mate", "include"),
        ), "2023 native single-cell astrocyte data. Index widths describe the libraries. "
           "Exact index-cycle schedules and occupied primer sites remain open."),
        panel(library.rows(), cls="long",
              caption="Regional transcriptome library from the 2024 Smart-seq3 method. "
                      "The 2023 astrocyte study supplies the run and index assignments above."),
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        '<p>The walkthrough starts with transcriptome cDNA from a sorted cell. '
        'The fluorescence signal used to select the cell is a separate measurement.</p>',
        retained_route(graph),
        '<details><summary>Post-selection transcriptome library workup</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "library", stop_steps={"recover_sorted"}), cls="long"),
        '</details>',
        '<details><summary>2024 method scope and downstream primer contact</summary>',
        completeness_markup(graph),
        f'<p>{chem.SOURCE}</p>',
        f'<p>{chem.CAVEAT}</p>',
        sp.read_spec_table(chem.READ_SPECS),
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></div>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
