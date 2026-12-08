#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import scnmt_seq as chem
from chemdraw import (
    MolecularState, Workflow, annotation_rows, panel, strand_row,
    workflow_from_protocol_graph, workflow_panel,
)
from page import head, info, table
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page
from seqprimers import read_spec_table

OUT = HERE.parent / "scnmt-seq.html"


def marked_cell_walkthrough(graph):
    states = graph.materials
    workflow = Workflow(MolecularState("EL16 cell with RNA and chromatin DNA",
                                       tuple(states["cell"].state.rows())), track_graph=False)
    workflow.react("Mark accessible GpCs in chromatin",
                   states["marked"].state.rows())
    workflow.react("Retain poly(A) RNA on beads and transfer the DNA-containing lysate",
                   states["rna_bound"].state.rows(),
                   note="The captured RNA is shown. The independently recovered DNA enters the next view.")
    return workflow


def dna_walkthrough(graph):
    states = graph.materials
    workflow = Workflow(MolecularState("Purified DNA from the separated lysate and washes",
                                       tuple(states["dna_clean"].state.rows())), track_graph=False)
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
        f'<h1>{chem.TITLE}</h1>', f'<p><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Both EL16 libraries used HiSeq 2500 paired 125-base reads. '
        'Plate-well identity links the separate RNA and DNA preparations from each cell.</p>',
        table(("Library", "What Read 1 and Read 2 report", "Library identifier"), (
            ("RNA", "Transcript sequence for gene-expression analysis", "Sample or well assignment"),
            ("DNA", "Bisulfite C/T calls for endogenous CpG methylation and marked GpC accessibility",
             "iTAG-derived sample or well assignment"),
        )),
        panel([strand_row(dna.library), *annotation_rows(dna.library)], cls="long",
              caption="Regional EL16 DNA endpoint after PE1.0/iTAG PCR. The source names "
                      "the DNA index primer. Native adapter bases, primer landings and "
                      "acquired index cycles remain open in both libraries."),
        '<p>DNA analysis excludes ambiguous GCG and off-target-sensitive CCG contexts.</p>',
        '<h2>Mark accessible DNA and separate it from poly(A) RNA</h2>',
        workflow_panel(marked_cell_walkthrough(graph), cls="long"),
        '<h2>From the recovered DNA fraction to the indexed library</h2>',
        '<p>Bisulfite converts unprotected genomic cytosines. Two 6NF synthesis stages '
        'supply the DNA PCR template. The complete oligo and its occupied contacts remain open.</p>',
        workflow_panel(dna_walkthrough(graph), cls="long"),
        '<details><summary>Independent RNA library from bead-captured transcripts</summary>',
        panel([strand_row(rna.library), *annotation_rows(rna.library)], cls="long",
              caption="EL16 transcriptome endpoint. Native Nextera XT ends remain regional."),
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
