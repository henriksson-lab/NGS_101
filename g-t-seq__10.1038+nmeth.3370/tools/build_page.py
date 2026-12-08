#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import gt_seq as chem
from batch_page import oligo_rows
from chemdraw import panel, workflow_from_protocol_graph, workflow_panel
from page import head, info, table
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page
from seqprimers import read_spec_table

OUT = HERE.parent / "g-t-seq.html"


def render_page():
    graph = chem.protocol_graph()
    rna = graph.materials["rna_library"]
    return assemble_page(graph, (
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', f'<p><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The 2015 Nextera XT route multiplexes individually barcoded libraries '
        'on a HiSeq 2500 in fast mode or a MiSeq. The selected libraries’ mate '
        'assignments, cycle counts and acquired index roles remain open.</p>',
        table(("Library", "Read sequence", "Sample identification"), (
            ("Transcriptome", "cDNA copied from the bead-retained mRNA",
             "Nextera XT library barcode"),
            ("Genome", "Genomic DNA recovered from the liquid and amplified by MDA",
             "Separate Nextera XT library barcode"),
        )),
        panel(rna.state.rows(), cls="long",
              caption="Inferred transcriptome library region from the 2015 Nextera XT route. "
                      "Only the shared mosaic end is assigned. Native insert junctions and "
                      "primer contacts remain open."),
        '<h2>Capture mRNA while recovering genomic DNA separately</h2>',
        '<p>Oligo(dT) beads hold poly(A) RNA. The genomic DNA fraction combines the '
        'initial supernatant, four bead washes and the tip rinse from the same cell.</p>',
        workflow_panel(workflow_from_protocol_graph(graph, "retained_rna_beads"), cls="long"),
        '<h2>From bead-retained mRNA to the transcriptome library</h2>',
        '<p>Reverse transcription and template switching supply the ISPCR contacts. '
        'The retained cDNA is then tagged and indexed. The defining 2015 template-switch '
        'oligo has AC before its riboguanosines. The separate 2016 recipe gives ACAT.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, rna.id, stop_steps={"wash_rna_beads"},
            omit_unchanged={"rna_cleanup", "rna_xt_allocate", "rna_xt_neutralize",
                            "rna_xt_cleanup"}), cls="long"),
        '<details><summary>Independent genomic DNA and Nextera XT library</summary>',
        panel(graph.materials["dna_library"].state.rows(), cls="long",
              caption=chem.FINAL_LIBRARIES[1][3]),
        workflow_panel(workflow_from_protocol_graph(
            graph, "dna_submitted_pool", stop_steps={"pool_dna_fractions"}), cls="long"),
        '</details>',
        '<details><summary>Read tables, oligo orders and version evidence</summary>',
        *(f'<h3>{heading}</h3>' + read_spec_table(specs, chem.READ_SPECS_NOTE[heading])
          for heading, specs in chem.READ_SPECS.items()),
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
