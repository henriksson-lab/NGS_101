#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import scnmt_seq as chem
from chemdraw import (
    MolecularState, Row, Workflow, annotation_rows, panel, strand_row,
    workflow_from_protocol_graph, workflow_panel,
)
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page
from seqprimers import read_spec_table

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
        workflow.react(title, states[endpoint].state.rows(), note=note)
    final = states["dna_library"].state
    workflow.react("Amplify with PE1.0 and iTAG and recover the indexed DNA library",
                   [strand_row(final), *annotation_rows(final)])
    return workflow


def render_page():
    graph = chem.protocol_graph().require_publishable()
    dna = graph.sequencing["dna_sequencing_pool"]
    rna = graph.sequencing["rna_library"]
    return assemble_page(graph, (
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The separate RNA and DNA libraries both used two 125-base reads on HiSeq 2500. '
        'Read 1 and Read 2 cover opposite library ends. Plate-well identity links '
        'the two libraries from one cell. Exact primer sites and acquired index '
        'cycles remain open in both libraries.</p>',
        '<p><strong>DNA library.</strong> In the mapped original DNA orientation, '
        'C reports a protected cytosine and T a converted cytosine. C at ACG or TCG '
        'reports endogenous CpG methylation. C at GCA, GCC or GCT reports GpC '
        'accessibility marking. The analysis excludes GCG ambiguity and CCG '
        'off-target sensitivity from CpG calls.</p>',
        panel([strand_row(dna.library), *annotation_rows(dna.library)], cls="long",
              caption="Regional EL16 DNA endpoint after PE1.0/iTAG PCR with iTAG-associated well identity."),
        '<p><strong>RNA library.</strong> Both reads report transcript sequence for '
        'gene-expression analysis.</p>',
        panel([strand_row(rna.library), *annotation_rows(rna.library)], cls="long",
              caption="Regional EL16 transcriptome endpoint from the independently captured poly(A) RNA."),
        '<h2>From accessibility marking to the indexed DNA library</h2>',
        '<p>Two 6NF synthesis stages supply the DNA PCR template. The complete '
        '6NF sequence and its occupied contacts remain open.</p>',
        workflow_panel(dna_walkthrough(graph), cls="long"),
        '<details><summary>Independent RNA library from bead-captured transcripts</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "rna_library", stop_steps={"capture_rna"}), cls="long"), '</details>',
        '<details><summary>Detailed EL16 reads and separate E14 and QC runs</summary>',
        *(f'<h3>{name}</h3>' + read_spec_table(chem.READ_SPECS[name], note)
          for name, note in (("RNA branch", "Paired transcript-derived reads report expression."),
                             ("DNA branch", "C/T calls report endogenous methylation and accessibility from marked GpC sites."))),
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
