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
from seqprimers import read_spec_table
import chem as model

OUT = HERE.parent / "sccat-seq.html"


def render():
    graph = model.protocol_graph().require_publishable()
    parts = [head(model.TITLE), '<div class="wrap" data-protocol-complete="true">',
             f'<h1>{model.TITLE}</h1>',
             f'<p class="research-notes"><a href="{model.NOTES}">Research notes</a></p>',
             info(model.SOURCE), handoff_section(graph),
             '<h2 id="sequencing-readout">Sequencing readout</h2>',
             info('The cytoplasm supplies the transcriptome library. The nucleus supplies '
                  'the chromatin-accessibility library. Both are sequenced as paired '
                  '50-base reads on the BGISEQ-500. The selected index assignments are open.')]
    for number, (heading, library, _primers, caption, _) in enumerate(model.FINAL_LIBRARIES, start=1):
        parts.extend((f'<h3 id="sequencing-library-{number}">{heading}</h3>',
                      panel(duplex_rows(library), caption=caption),
                      read_spec_table(model.READ_SPECS[heading],
                                      'Source-reported paired reads after conversion to DNA nanoballs.')))
    parts.extend((info(model.ENDPOINT_LIMITATION),
                  render_annotations(graph, AnnotationSlot.INTRO),
                  '<h2>From the separated cell fractions to BGISEQ libraries</h2>',
                  info('The cytoplasmic fraction supplies SMART-seq2 cDNA for tagmentation. '
                       'Tagmented nuclear DNA receives adapter and barcode ends through '
                       'PCR. The conversion diagrams show the inferred circle and DNA '
                       'nanoball stages. Whether both modalities entered one pool remains open.'),
                  render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
                  protocol_graph_panels(graph, collapse_precursors=True, first_view=(
                      ('rna_linear', 'first_strand'),
                      ('atac_linear', 'atac_clean'),
                      ('rna_loaded_library', 'rna_circle_aliquot'),
                      ('atac_loaded_library', 'atac_circle_aliquot'),
                  )),
                  render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
                  render_annotations(graph, AnnotationSlot.SEQUENCING),
                  '<details><summary>scCAT-seq oligo orders</summary><seq>',
                  *oligo_rows(model.oligos()), '</seq></details>', '</div>'))
    return '\n'.join(parts)


if __name__ == '__main__':
    OUT.write_text(render(), encoding='utf-8')
    print(f'wrote {OUT}')
