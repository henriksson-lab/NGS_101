#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import qbc as M
import seqprimers as sp
from chemdraw import (
    MolecularState, Workflow, annotation_rows, duplex_rows, panel, strand_row,
    workflow_from_protocol_graph, workflow_panel,
)
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page

OUT = HERE.parent / "qbc.html"


def targeted_rna_walkthrough(graph):
    states = graph.materials
    captured = states["reporters"].state[0]
    workflow = Workflow(MolecularState("Target cDNA with its QBC anchor", (strand_row(captured),)),
                        track_graph=False)
    for count, name in enumerate(("SC1", "SCN", "SC2", "SC3"), start=1):
        product = states[f"joined_round_{count}"].state[0]
        action = f"Ligate {name} to the cDNA in the selected split-pool well"
        workflow.react(action, [strand_row(product), *annotation_rows(product)])
    template = states["rna_template"].state
    workflow.react("Copy the recovered barcoded cDNA with the second-strand primer",
                   [strand_row(template), *annotation_rows(template)])
    workflow.react("Amplify the indexed RNA library", duplex_rows(states["rna_library"].state))
    return workflow


def render():
    graph = M.protocol_graph()
    rna = graph.sequencing["rna_library"]
    protein = graph.sequencing["protein_library"]
    return assemble_page(graph, (
        head("Quantum Barcoding chemistry"),
        '<div class="wrap" data-protocol-complete="true"><h1>Quantum Barcoding (QBC)</h1>',
        '<p class="research-notes"><a href="01_qbc.html">Research notes</a></p>',
        info('O’Huallachain et al., <a href="https://doi.org/10.1038/s42003-020-0896-2">Communications Biology (2020)</a>.'),
        '<p>The targeted-RNA assay counts endogenous transcripts per cell. '
        'The published human Nalm6 and mouse BW5147 mixture used NextSeq.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_content_table(rna.library, rna.primers, rna.read_lengths, rna.read_uses,
                              acquisition_unspecified=rna.acquisition_unspecified),
        panel(duplex_rows(rna.library), cls="long",
              caption="Kit-qualified RNA library. The compatible Read 1 path crosses "
                      "the UMI and four cell subcodes before target cDNA. Two 8-base "
                      "sample-index positions belong to the RNA kit architecture."),
        '<p>The paper reports single-end and paired-end runs across applications. '
        'The NextSeq mixture’s acquisition mode, cycle counts and index members remain open.</p>',
        '<h2>How the cDNA acquires a cell barcode</h2>',
        '<p>Each split-pool round adds one subcode to the same growing strand. '
        'SC3 also adds the UMI. The target-directed second-strand primer supplies '
        'the opposite Illumina arm before indexed amplification. The Methods and supplement '
        'print different terminal modifications for Splint6.</p>',
        workflow_panel(targeted_rna_walkthrough(graph)),
        '<details><summary>Splint6 docking, reagent orders and source differences</summary>',
        panel(M.splint_scene().rows(), cls="long"),
        M.SPLINT6_TOPOLOGY.folded_panel(
            "Four docking windows on one scaffold place SC1, SCN, SC2 and SC3 in order."),
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW, AnnotationSlot.SEQUENCING,
        '</details>',
        '<details><summary>Compatible targeted-RNA primer sites</summary>',
        sp.section(rna.library, rna.primers, required_roles=rna.required_roles,
                   acquisition_unspecified=rna.acquisition_unspecified, show_read_content=False),
        info(rna.limitation), '</details>',
        '<details><summary>Separate antibody reporter library and readout</summary>',
        panel(duplex_rows(protein.library), cls="long"),
        sp.section(protein.library, protein.primers, required_roles=protein.required_roles,
                   read_lengths=protein.read_lengths, read_uses=protein.read_uses,
                   unplaced_reads=protein.unplaced_reads, unassigned_roles=protein.unassigned_roles,
                   acquisition_unspecified=protein.acquisition_unspecified,
                   read_length_basis=protein.read_length_basis),
        info(protein.limitation),
        workflow_panel(workflow_from_protocol_graph(graph, "protein_library",
                                                   stop_steps={"separate_branches"})),
        '</details>',
        '<details><summary>Full split-pool and library preparation</summary>',
        WorkflowSection("Source molecular workflow and material outcomes"), '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
