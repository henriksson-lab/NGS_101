#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import scnmt_seq as chem
from chemdraw import (
    MolecularState, Row, Workflow, annotation_rows, strand_row,
    workflow_from_protocol_graph, workflow_panel,
)
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, WorkflowSection, assemble_page

OUT = HERE.parent / "scnmt-seq.html"


def dna_walkthrough(graph):
    states = graph.materials
    workflow = Workflow(MolecularState("EL16 cell with RNA and chromatin DNA",
                                       tuple(states["cell"].state.rows())), track_graph=False)
    workflow.react("Mark accessible GpCs in chromatin",
                   states["marked"].state.rows())
    workflow.react("Capture RNA separately and recover the DNA fraction",
                   [*states["dna_clean"].state.rows(), Row(chunks=[]),
                    *states["washed_rna"].state.rows()],
                   name="Separately recovered lysate DNA and bead-bound RNA",
                   note="Bead washes join the DNA lysate. The displayed oligo-dT contact is regional. "
                        "The captured RNA continues into its own library.")
    for endpoint, title in (
        ("converted", "Convert unprotected cytosines in the original DNA"),
        ("dna_first_copy", "Copy converted strands in the first 6NF synthesis"),
        ("second_copy", "Make the second 6NF copy from the recovered first-stage products"),
    ):
        note = ("ExoI treatment and bead recovery precede the second synthesis. "
                "The retained original/copy mixture remains unassigned."
                if endpoint == "second_copy" else "")
        if endpoint == "second_copy":
            note += (" Clark’s 2019 protocol specifies a different second handle, shown "
                     "here as a candidate because the 2018 Methods names 6NF again.")
        workflow.react(title, states[endpoint].state.rows(), note=note)
    final = states["dna_library"].state
    workflow.react("Amplify with PE1.0 and iTAG and recover the indexed DNA library",
                   [strand_row(final), *annotation_rows(final)],
                   note="The named primer families supply P5 and P7. The occupied EL16 "
                        "second-priming site remains open.")
    return workflow


def render_page():
    graph = chem.protocol_graph().require_publishable()
    dna = SequencingReadout(
        "dna_sequencing_pool", caption="Candidate PE1.0/iPCRTag library · DNA branch",
        reads=(
            SourceRead("Read 1", 125, "Bisulfite-derived DNA from the PE1.0 side.", "include"),
            SourceRead("Read 2", 125, "Opposite bisulfite-derived DNA mate from the iPCRTag side.", "include"),
        ),
    )
    rna = SequencingReadout(
        "rna_library", caption="Inferred Nextera XT library · RNA branch",
        reads=(
            SourceRead("Read 1", 125, "Transcript-derived insert from the s5-tagged end.", "include"),
            SourceRead("Read 2", 125, "Opposite transcript-derived insert mate from the s7-tagged end.", "include"),
        ),
    )
    return assemble_page(graph, (
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info(chem.SOURCE),
        '<h2>DNA library from accessibility-marked chromatin</h2>',
        '<p>The 2018 Methods names 6NF for both synthesis stages. Clark’s 2019 protocol '
        'specifies different handles. Its second-stage contact is shown as a candidate.</p>',
        workflow_panel(dna_walkthrough(graph), cls="long"),
        '<h2>RNA library from bead-captured transcripts</h2>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "rna_library", stop_steps={"capture_rna"}), cls="long"),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<p>Both EL16 libraries used paired 125-base reads on HiSeq 2500. Plate-well identity '
        'links the independent libraries from one cell.</p>',
        '<h3>DNA library</h3>',
        '<p>In mapped DNA orientation, C represents a protected cytosine and T a converted '
        'cytosine. C at ACG or TCG reports endogenous CpG methylation. C at GCA, GCC or '
        'GCT reports GpC accessibility marking. Computational context filtering excludes GCG '
        'ambiguity and CCG off-target sensitivity.</p>',
        dna.render_library(graph),
        '<h3>RNA library</h3>',
        '<p>Both reads report transcript sequence for gene-expression analysis.</p>',
        rna.render_library(graph), '</section>',
        '<details><summary>Separate E14 and pilot sequencing runs</summary>',
        *(info(note) for note in chem.READ_SPECS_NOTE.values()),
        '</details>',
        '<details><summary>Source oligos and conditional primer contacts</summary>',
        info(chem.CAVEAT),
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW, AnnotationSlot.SEQUENCING,
        '</details>',
        '<details><summary>Complete molecular routes and material outcomes</summary>',
        WorkflowSection("Source preparation of the DNA and RNA branches"), '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
