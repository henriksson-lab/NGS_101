#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import gt_seq as chem
from batch_page import oligo_rows
from chemdraw import workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, WorkflowSection, assemble_page

OUT = HERE.parent / "g-t-seq.html"


def render_page():
    graph = chem.protocol_graph()
    rna_workflow = workflow_from_protocol_graph(
        graph, "rna_submitted_pool",
        omit_unchanged={"rna_cleanup", "rna_xt_allocate", "rna_xt_neutralize", "rna_sequencing_handoff"},
    )
    dna_workflow = workflow_from_protocol_graph(
        graph, "dna_submitted_pool", stop_steps={"pool_dna_fractions"},
        omit_unchanged={"wga_cleanup", "dna_xt_allocate", "dna_xt_neutralize", "dna_sequencing_handoff"},
    )
    return assemble_page(graph, (
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', f'<p><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<h2>From the cell lysate to the transcriptome library</h2>',
        '<p>Oligo(dT) beads hold poly(A) RNA. The genomic DNA fraction combines the '
        'initial supernatant, four bead washes and the tip rinse from the same cell. '
        'The 2015 template-switch oligo has AC before its riboguanosines. '
        'The separate 2016 recipe gives ACAT.</p>',
        workflow_panel(rna_workflow, cls="long", caption="Bead-retained RNA to the transcriptome pool"),
        '<h2>From the recovered DNA to the genome library</h2>',
        '<p>The selected genomic branch amplifies DNA with GenomiPhi V2. Each '
        'purified branch is independently tagmented, indexed and pooled.</p>',
        workflow_panel(dna_workflow, cls="long", caption="Recovered genomic DNA to the genome pool"),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        SequencingReadout("rna_submitted_pool", caption="Inferred transcriptome Nextera XT library",
                          note="The compatible insert contacts face into the cDNA copied from bead-bound RNA."
                          ).render_library(graph),
        SequencingReadout("dna_submitted_pool", caption="Inferred genome Nextera XT library",
                          note="The compatible insert contacts face into the MDA-derived DNA."
                          ).render_library(graph),
        '</section>',
        '<details><summary>Oligo orders, run details and source scope</summary>',
        '<seq>', *oligo_rows(chem.oligos()), '</seq>',
        info(chem.CAVEAT),
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW, AnnotationSlot.SEQUENCING,
        '</details>',
        '<details><summary>Complete separation, preparation and material outcomes</summary>',
        WorkflowSection("Source molecular workflows and material outcomes"), '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
