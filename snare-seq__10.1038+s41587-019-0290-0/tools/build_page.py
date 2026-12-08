#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations
from seqprimers import read_content_table, section
import chem as model

OUT = HERE.parent / "snare-seq.html"


def render():
    graph = model.protocol_graph().require_publishable()
    plans = (
        ('Transcriptome library', graph.sequencing['rna_hiseq_input'],
         'Read 1 supplies the 12-base cell barcode and eight-base UMI. Read 2 supplies 80 bases of cDNA. RNA index reads are unassigned.',
         'INFERRED — RNA library ends beyond the bead-derived handle'),
        ('Chromatin-accessibility library', graph.sequencing['atac_hiseq_input'],
         'Read 1 supplies the shared barcode and UMI. Index 1 and Read 2 each read 75 genomic bases. The eight-base Index 2 read demultiplexes samples.',
         'The Index 2 landing and selected index-primer member remain open'),
    )
    parts = [head(model.TITLE), '<div class="wrap" data-protocol-complete="true">',
             f'<h1>{model.TITLE}</h1>',
             f'<p class="research-notes"><a href="{model.NOTES}">Research notes</a></p>',
             info(model.SOURCE), handoff_section(graph),
             '<h2 id="sequencing-readout">Sequencing readout</h2>']
    for number, (name, plan, summary, caption) in enumerate(plans, start=1):
        parts.extend((f'<h3 id="sequencing-library-{number}">{name}</h3>', info(summary),
                      panel(duplex_rows(plan.library), caption=caption),
                      read_content_table(plan.library, plan.primers, plan.read_lengths,
                                         plan.read_uses, plan.acquired_roles,
                                         unassigned_roles=plan.unassigned_roles,
                                         unplaced_reads=plan.unplaced_reads)))
    parts.extend((info('Both libraries use HiSeq 2500. The Methods identify the HP10 and HP11 primer mixes. '
                       'Their Nextera landing sites are inferred.'),
                  render_annotations(graph, AnnotationSlot.INTRO),
                  '<h2>From the shared bead barcode to separate sequencing libraries</h2>',
                  info('The bead captures polyadenylated RNA and splint-linked accessible DNA. '
                       'The splint order is in Supplementary Table S4, despite the Methods reference '
                       'to Table S3. After the shared preamplification, the RNA fraction receives '
                       'Nextera XT library ends, while the accessibility fraction receives the '
                       'P50x-Tso and Ad2.x indexing primers.'),
                  render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
                  protocol_graph_panels(graph, collapse_precursors=True, first_view=(
                      ('barcoded_cdna', 'wash_rt_buffer_kept'),
                      ('common_preamp', 'preamp_beads'),
                      ('rna_library', 'rna_enriched'),
                      ('atac_library', 'atac_half'),
                  )),
                  render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
                  render_annotations(graph, AnnotationSlot.SEQUENCING)))
    for name, plan, _, _ in plans:
        parts.extend((f'<details><summary>{name} sequencing-primer comparison</summary>',
                      section(plan.library, plan.primers, required_roles=plan.required_roles,
                              read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                              unassigned_roles=plan.unassigned_roles, unplaced_reads=plan.unplaced_reads,
                              show_read_content=False),
                      '</details>'))
    parts.extend(('<details><summary>Splint-table correction and RNA end provenance</summary>',
                  info(model.CAVEAT), '</details>',
                  '<details><summary>SNARE-seq oligo orders</summary><seq>',
                  *oligo_rows(model.oligos()), '</seq></details>', '</div>'))
    return '\n'.join(parts)


if __name__ == '__main__':
    OUT.write_text(render(), encoding='utf-8')
    print(f'wrote {OUT}')
