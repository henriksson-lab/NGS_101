#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

from batch_page import oligo_rows
from chemdraw import (duplex_rows, panel, protocol_graph_panels,
                      workflow_from_protocol_graph, workflow_panel)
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
             '<p><strong>Read 1 and Read 2</strong> map transcript cDNA from the cytoplasm '
             'or accessible genomic DNA from the nucleus, depending on the library. '
             'Both libraries use 50-base mates on the BGISEQ-500. Index assignments are unverified.</p>']
    for number, (heading, library, _primers, caption, _) in enumerate(model.FINAL_LIBRARIES, start=1):
        parts.extend((f'<h3 id="sequencing-library-{number}">{heading}</h3>',
                      panel(duplex_rows(library), caption=caption)))
    parts.extend((info(model.ENDPOINT_LIMITATION),
                  render_annotations(graph, AnnotationSlot.INTRO),
                  '<h2>From tagged nuclear DNA to the chromatin library</h2>',
                  info('The cytoplasmic fraction supplies SMART-seq2 cDNA for tagmentation. '
                       'Tagmented nuclear DNA receives adapter and barcode ends through '
                       'PCR. The conversion diagrams show the inferred circle and DNA '
                       'nanoball stages. Whether both modalities entered one pool remains open.'),
                  render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
                  protocol_graph_panels(graph, collapse_precursors=True, first_view=(
                      ('atac_linear', 'atac_clean'),
                      ('atac_loaded_library', 'atac_circle_aliquot'),
                  )),
                  '<details><summary>Transcriptome library from the cytoplasm</summary>',
                  workflow_panel(workflow_from_protocol_graph(
                      graph, 'rna_loaded_library', stop_steps=frozenset({'separate'}),
                      omit_unchanged=frozenset({'clean_cdna', 'release_rna_tn5', 'rna_allocate_qubit',
                                                'rna_pool_libraries', 'rna_allocate_circle_input'})),
                      caption='From cytoplasmic RNA to transcriptome DNA nanoballs'),
                  '</details>',
                  '<details><summary>Transcriptome and chromatin read settings</summary>',
                  *(f'<h3>{heading}</h3>' + read_spec_table(
                      specs, 'Source-reported paired reads after conversion to DNA nanoballs.')
                      for heading, specs in model.READ_SPECS.items()),
                  '</details>',
                  render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
                  render_annotations(graph, AnnotationSlot.SEQUENCING),
                  '<details><summary>scCAT-seq oligo orders</summary><seq>',
                  *oligo_rows(model.oligos()), '</seq></details>', '</div>'))
    return '\n'.join(parts)


if __name__ == '__main__':
    OUT.write_text(render(), encoding='utf-8')
    print(f'wrote {OUT}')
