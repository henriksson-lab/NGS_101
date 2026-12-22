#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import icicle_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import (
    MolecularState, Workflow, duplex_rows,
    workflow_from_protocol_graph, workflow_panel,
)
from page import head, info, table
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page

OUT = HERE.parent / "icicle-seq.html"


def atac_walkthrough(graph):
    states = graph.materials
    workflow = Workflow(MolecularState(
        "Gap-filled fragments and antibody tags in the GEM",
        tuple(states["gap_filled"].state.rows())),
        track_graph=False)
    workflow.react("Copy the ATAC and antibody-tag molecules from GEM bead oligos",
                   states["first_atac_copy"].state.rows())
    workflow.react("Copy ATAC linearly and amplify antibody tags exponentially",
                   states["barcoded"].state)
    workflow.react("Index the ATAC-directed aliquot and recover the library",
                   duplex_rows(states["atac_spri_kept"].state))
    return workflow


def render():
    graph = M.protocol_graph()
    atac = graph.sequencing["atac_sequencing_stock"]
    adt = graph.sequencing["adt_sequencing_stock"]
    lengths = atac.read_lengths
    return assemble_page(graph, (
        head(M.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{M.TITLE}</h1>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        info(M.SOURCE),
        '<p>ICICLE-seq pairs chromatin accessibility with antibody-derived tags '
        'by carrying the same GEM cell barcode into two separately indexed libraries.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        table(("Acquired read", "ATAC library", "Antibody-tag library"), (
            (f"Read 1 · {lengths['Read 1']} cycles",
             "Cell barcode and UMI", "Cell barcode and UMI"),
            (f"Index 1 (i7) · {lengths['Index 1 (i7)']} cycles",
             "ATAC sample index", "ADT sample index"),
            (f"Read 2 · {lengths['Read 2']} cycles",
             "Genomic accessibility fragment", "Antibody identity"),
        )),
        sp.diagram(atac.library, atac.primers,
                   caption="Inferred ICICLE ATAC library from the ATAC-directed aliquot. "
                           "Read 2 enters the genomic insert. The 16-base cell barcode and "
                           "12-base UMI split is inferred from the v3.1 scaffold."),
        sp.diagram(adt.library, adt.primers,
                   caption="Inferred ICICLE antibody-tag library from the ADT-directed aliquot. "
                           "Index 1 and Read 2 use inferred TruSeq Small RNA contacts on the printed ADT-i7 arm."),
        '<p>Index 1 separates samples in each library. For the antibody-tag library the source '
        'names a TruSeq small RNA/i7 Read 2 site; the printed ADT-i7 arm forms the standard '
        'TruSeq Small RNA index and Read 2 contacts, drawn as inferred.</p>',
        '<h2>From the barcoded GEM to the ATAC library</h2>',
        '<p>Gap filling creates the poly(A) interval that accepts the bead oligo on '
        'the selected ATAC fragment. Bead-primed copying gives both molecular classes their cell identifiers. '
        'After recovery and selection, separate aliquots supply the ATAC and antibody indexing PCRs.</p>',
        workflow_panel(atac_walkthrough(graph)),
        '<details><summary>Antibody-tag library indexing PCR and primer sites</summary>',
        info(adt.limitation),
        sp.section(adt.library, adt.primers, required_roles=adt.required_roles,
                   read_lengths=adt.read_lengths, read_uses=adt.read_uses,
                   unplaced_reads=adt.unplaced_reads, unassigned_roles=adt.unassigned_roles),
        workflow_panel(workflow_from_protocol_graph(
            graph, "adt_spri_kept", stop_steps={"split"})),
        '</details>',
        '<details><summary>ATAC primer sites and calculated read positions</summary>',
        sp.section(atac.library, atac.primers, required_roles=atac.required_roles,
                   read_lengths=lengths, read_uses=atac.read_uses,
                   unplaced_reads=atac.unplaced_reads, unassigned_roles=atac.unassigned_roles),
        '</details>',
        '<details><summary>Source oligos and commercial scaffold evidence</summary>',
        f'<p>{M.CAVEAT}</p>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW, AnnotationSlot.SEQUENCING,
        '</details>',
        '<details><summary>Complete joint preparation and separate quality measurements</summary>',
        WorkflowSection("Source molecular workflows and QC branches"), '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
