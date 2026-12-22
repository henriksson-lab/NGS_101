#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations
from seqprimers import read_spec, read_spec_table
import chem as model

OUT = HERE.parent / "sccat-seq.html"



def render():
    graph = model.protocol_graph().require_publishable()
    parts = [
        head(model.TITLE),
        '<div class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true">',
        f'<h1>{model.TITLE}</h1>', info(model.SOURCE),
        '<p><a href="#sequencing-readout">Sequencing readout</a> · '
        f'<a href="{model.NOTES}">Research notes</a></p>',
        info(model.SUMMARY), handoff_section(graph),
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>Library preparation</h2>',
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        protocol_graph_panels(
            graph, collapse_precursors=True, first_view=(
                ("atac_loaded_library", "nucleus"),
                ("rna_loaded_library", "cytoplasm"),
            ),
        ),
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        '<p>The two libraries are from HCT116 batch 2, cell 24. Each run has two deposited '
        '50-base mates. Observed read-through from short inserts supports local windows at '
        'the opposite mosaic end and s7 in Read 1, and the opposite mosaic end and s5 in Read 2. '
        'The repeat diagrams mark the retained windows where shown.</p>',
        '<p>The study describes trimming the ATAC reads before genome alignment and filtering '
        'the RNA reads against ribosomal RNA. The submitted mate files leave the exact '
        'pre-deposition trimming and retained adapter extent open.</p>',
    ]
    for branch, heading, content, observation in (
        ("atac", "Chromatin-accessibility library", "Accessible nuclear genomic DNA",
         "Two Read 1 windows continue into GTC, and two Read 2 windows continue into AAG."),
        ("rna", "Transcriptome library", "Cytoplasmic transcript-derived cDNA",
         "Two Read 2 windows continue into A. One Read 1 window shows G beyond s7."),
    ):
        terminal = branch + "_loaded_library"
        experiment = model.HCT116_EXPERIMENTS[branch]
        plan = graph.sequencing[terminal]
        archive, = plan.deposited_reads
        parts.extend((
            f'<h3>{heading}</h3>',
            f'<p>{observation} <a href="{archive.source_url}">CNGB run {archive.accession}</a> · '
            f'<a href="{model.HCT116_EXPERIMENT_ENDPOINT}{experiment}">Experiment {experiment}</a></p>',
            panel(graph.materials[terminal].state.rows(), cls="long",
                  caption=f"{heading} on the loaded DNA nanoball. The repeat is inferred. "
                          "The BGISEQ-500 primer sites and exact repeat closure remain unresolved."),
            read_spec_table(
                [read_spec(role, length, content, "include")
                 for role, length in plan.read_lengths.items()],
                "The study reports paired-end 50-base sequencing. Index acquisition remains unassigned.",
            ),
        ))
    parts.extend((
        '</section>',
        '<details><summary>BGISEQ-500 benchmark calling and export</summary>'
        '<p>The cited benchmark reports the 1.0.06 sequence process and Zebracall 0.5.0.13875, '
        'followed by conversion to Phred+33 FASTQ. The selected HCT116 records leave the deployed '
        'reagent set and acquisition process open. '
        '<a href="https://doi.org/10.17504/protocols.io.pq7dmzn">BGISEQ-500 benchmark, steps 7–9</a></p></details>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '<details><summary>scCAT-seq oligo orders</summary><seq>',
        *oligo_rows(model.oligos()), '</seq></details>', '</div>',
    ))
    return '\n'.join(parts)


if __name__ == '__main__':
    OUT.write_text(render(), encoding='utf-8')
    print(f'wrote {OUT}')
