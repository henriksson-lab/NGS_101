#!/usr/bin/env python3
"""Build DR-seq native genome and transcriptome readout views."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, assemble_page

OUT = HERE.parent / "dr-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<p><a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From the shared amplification to the indexed genome library</h2>',
        info("The main text gives eight random bases in Ad-2. The supplement specifies "
             "a terminal GGG or TTT. The modeled variable region retains eight positions."),
        info("The biotinylated P3 and P2 orders differ as printed. The genome route retains "
             "the saved supernatant and bead washes after magnetic depletion."),
        workflow_panel(workflow_from_protocol_graph(
            graph, "dna_library", omit_unchanged={
                "p2_assay_allocation", "p2_cleanup", "p3_allocation", "sheared_cleanup",
                "sheared_dna_assay_allocation", "depletion_cleanup", "dna_preindex_recovery",
            }), cls="long", caption="Cell lysate to the indexed genome library"),
        '<h2>From the RNA aliquot to the transcriptome library</h2>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "rna_library", stop_steps={"split"}), cls="long"),
        '<details><summary>Full shared preparation, branch workups and other material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Oligo orders and source evidence</summary>',
        info(M.CAVEAT), '<seq>', *oligo_rows(M.oligos()), '</seq>',
        AnnotationSlot.INTRO, AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<h3>Genome library</h3>',
        SequencingReadout(
            "dna_library",
            caption="Inferred NEBNext Ultra genome library with a compatible multiplex index",
            note="The reference depicts E7335 Index 1. The paper reports a different index primer "
                 "for each cell and paired 50- or 100-base reads. The DNA aliquot may still contain "
                 "cDNA. Aligning the mates against a genome with coding sequences masked "
                 "excludes ambiguous reads during analysis.",
        ).render_library(graph),
        '<h3>Transcriptome library</h3>',
        SequencingReadout(
            "rna_library",
            caption="Inferred RP1/RPIX transcriptome library, with the 8-base Ad-1x cell barcode",
            reads=(SourceRead("Read 1", 100, "Left mate identifies the cell from Ad-1x", "extract"),
                   SourceRead("Read 2", 100, "Right mate maps to the transcriptome after Ad-2 trimming",
                              "extract_then_include")),
        ).render_library(graph),
        '</section>',
        '</main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
