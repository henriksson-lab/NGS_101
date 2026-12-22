#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

from batch_page import oligo_rows
from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, handoff_section, render_annotations
import chem as model

OUT = HERE.parent / "oak.html"


def render():
    graph = model.protocol_graph().require_publishable()
    parts = [head(model.TITLE), '<div class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true">',
             f'<h1>{model.TITLE}</h1>',
             f'<p class="research-notes"><a href="{model.NOTES}">Research notes</a></p>',
             info(model.SOURCE),
             '<p>Droplet barcodes and aliquot indexes together distinguish cells that shared a droplet. '
             '<a href="#sequencing-readout">Jump to sequencing readout</a>.</p>']
    parts.extend((handoff_section(graph),
                  '<h2>From a shared Multiome droplet to the RNA library</h2>',
                  '<p>Transposed DNA and cDNA acquire droplet barcodes in the same GEM and '
                  'are preamplified together. Both library preparation aliquots receive mixed material. '
                  'The Multiome RNA branch adds the aliquot index at i5.</p>',
                  '<p>The archived and publisher Methods name different preamplification part numbers. '
                  '10x does not print the Pre-Amp Primer sequences, so the preamplification contacts '
                  'are not drawn. The Rev A RNA adapter drawings '
                  'agree at the ligating end and disagree on the distal C. The Multiome Rev A appendix supplies the compatible ATAC structure.</p>',
                  render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
                  workflow_panel(workflow_from_protocol_graph(
                      graph, 'multi_rna_library', stop_steps=frozenset({'multi_gem_oligo_release'}),
                      omit_unchanged=frozenset({'multi_gem_quench', 'multi_carrier_wash', 'multi_silane',
                                                'multi_preamp_cleanup', 'multi_rna_ligation_cleanup'})),
                      caption='From GEM barcoding to the indexed Multiome RNA library'),
                  '<h2>Multiome ATAC library from the sibling aliquot</h2>',
                  workflow_panel(workflow_from_protocol_graph(
                      graph, 'atac_size_clean', stop_steps=frozenset({'multi_preamp_cleanup'})),
                      caption='From a sibling aliquot to the indexed chromatin-accessibility library'),
                  '<h2>Independent RNA-only library</h2>',
                  workflow_panel(workflow_from_protocol_graph(
                      graph, 'rna_library', stop_steps=frozenset({'rna_partition'}),
                      omit_unchanged=frozenset({'rna_carrier_wash', 'rna_silane', 'rna_ligation_cleanup',
                                                'rna_allocate_final_qc'})),
                      caption='From RNA-only GEM barcoding to the pooled library'),
                  '<details><summary>Full droplet preparation and material outcomes</summary>',
                  protocol_graph_panels(graph, collapse_precursors=True), '</details>',
                  '<details><summary>Published preamplification and adapter discrepancies</summary>',
                  render_annotations(graph, AnnotationSlot.INTRO), '</details>',
                  render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
                  render_annotations(graph, AnnotationSlot.SEQUENCING),
                  '<details><summary>Fixation recipes and historical vendor end provenance</summary>',
                  info(model.CAVEAT), '</details>',
                  '<details><summary>OAK oligo orders</summary><seq>',
                  *oligo_rows(model.oligos()), '</seq></details>'))
    parts.extend((
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<p>RNA Read 1 supplies the droplet barcode and UMI. Read 2 maps the transcript. '
        'Index 1 identifies the library and Index 2 identifies the aliquot.</p>',
        '<p>ATAC mates map accessible DNA, with an aliquot identifier in i7 and droplet identity '
        'in i5. The 24-base i5 stream appears as FASTQ R2. The Methods report 49 cycles for the '
        'second genomic read, which appears as 50 bases in FASTQ R3.</p>',
    ))
    terminals = ("rna_library", "multi_rna_library", "atac_size_clean")
    for terminal, (heading, _, _, caption, _) in zip(terminals, model.FINAL_LIBRARIES, strict=True):
        parts.extend((f'<h3>{heading}</h3>',
                      SequencingReadout(terminal, caption=caption).render_library(graph)))
    parts.extend(('</section>', '</div>'))
    return '\n'.join(parts)


if __name__ == '__main__':
    OUT.write_text(render(), encoding='utf-8')
    print(f'wrote {OUT}')
