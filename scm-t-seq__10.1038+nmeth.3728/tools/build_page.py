#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from batch_page import oligo_rows
from chemdraw import workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, WorkflowSection, assemble_page

OUT = HERE.parent / "scm-t-seq.html"


def render_page():
    graph = chem.protocol_graph().require_publishable()
    dna = SequencingReadout(
        "dna_sequencing_pool", caption="Inferred methylome duplex · PE1.0 and iPCRTag",
        reads=(
            SourceRead("Read 1", 125, "PE1.0-side random hexamer, then bisulfite-derived DNA.",
                       "include"),
            SourceRead("Read 2", 125, "Opposite random hexamer, then bisulfite-derived DNA.",
                       "include"),
        ),
    )
    rna = SequencingReadout(
        "rna_sequencing_pool", caption="Inferred transcriptome duplex · Nextera XT",
        reads=(
            SourceRead("Read 1", 125, "Transcript-derived insert from the s5-tagged end.", "include"),
            SourceRead("Read 2", 125, "Opposite transcript-derived insert mate from the s7-tagged end.",
                       "include"),
        ),
    )
    return assemble_page(graph, (
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info(chem.SOURCE),
        '<h2>DNA methylome library from the recovered genomic fraction</h2>',
        '<p>Oligo(dT) beads retain poly(A) RNA. The supernatant and retained washes supply '
        'the DNA fraction. Bisulfite modifies original DNA, and two N6 primers introduce '
        'opposite handles. An extra bead cleanup recovers the copied template before indexed PCR. '
        'Primer-derived material can also reach the sequencing pool.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "dna_final_library", stop_steps={"dna_recovery"},
            omit_unchanged={"dna_first_cleanup"}), cls="long"),
        '<h2>RNA library from bead-captured transcripts</h2>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "rna_xt_cleanup_retained", stop_steps={"separate"}), cls="long"),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<p>Both pools used paired 125-base reads on HiSeq 2000. Physical separation '
        'and paired plate-well provenance connect the two libraries from one cell.</p>',
        '<h3>DNA methylome</h3>',
        '<p>After trimming the six priming bases from both mates, the analysis aligns '
        'them separately for methylation calling. The diagram shows the target duplex.</p>',
        dna.render_library(graph),
        '<h3>RNA transcriptome</h3>',
        '<p>Both mates report transcript sequence for expression analysis.</p>',
        rna.render_library(graph), '</section>',
        '<details><summary>Source oligos and reference conditions</summary>',
        '<seq>', *oligo_rows(chem.oligos()), '</seq>',
        info(chem.CAVEAT),
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW, AnnotationSlot.SEQUENCING,
        '</details>',
        '<details><summary>Complete preparation, separate pools and material outcomes</summary>',
        WorkflowSection("Source molecular workflows and material outcomes"), '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
