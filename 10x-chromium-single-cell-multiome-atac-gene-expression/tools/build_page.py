#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, handoff_section, render_annotations
import multiome as model

OUT = HERE.parent / "multiome.html"


def render():
    graph = model.protocol_graph().require_publishable()
    plans = (
        ("Gene expression", "gex_retained_library",
         "Read 1 carries the 16-base GEM barcode and 12-base UMI. Read 2 gives the transcript. Both index reads identify the sample.",
         "Rev G gene-expression library"),
        ("Chromatin accessibility", "atac_retained_library",
         "Read 1 and Read 2 map accessible DNA. Index 1 identifies the sample. In the standard recipe, Index 2 reads an eight-base spacer and the 16-base GEM barcode.",
         "Rev G ATAC library"),
    )
    parts = [head(model.TITLE), '<div class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true">',
             f'<h1>{model.TITLE}</h1>',
             f'<p class="research-notes"><a href="{model.NOTES}">Research notes</a></p>',
             info(model.SOURCE),
             info("<strong>Direct preview.</strong> The guide provides both final library sequences. "
                  "The pathway to those products includes inferred intermediates; 10x does not "
                  "describe the ATAC barcode join."),
             handoff_section(graph)]
    parts.extend((render_annotations(graph, AnnotationSlot.INTRO),
                  '<h2>From the barcoded GEM products to the two libraries</h2>',
                  info('Accessible chromatin is tagged before partitioning. RNA-derived cDNA '
                       'and tagged DNA acquire the same GEM barcode before joint '
                       'preamplification. The two early routes show inferred intermediates '
                       'anchored by the guide’s printed bead arms. The guide prints the final '
                       'libraries independently. The GEX adaptor is the same-part PN-2000094 printed '
                       'in CG000315. 10x does not describe the ATAC barcode join or print the '
                       'Pre-Amp Primer sequences, so those contacts are not drawn.'),
                  render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
                  protocol_graph_panels(graph, collapse_precursors=True, first_view=(
                      ('barcoded_gem', 'tagged_nucleus'),
                      ('preamp', 'recovered'),
                      ('gex_selected_library', 'rna_branch'),
                      ('atac_selected_library', 'atac_branch'),
                  )),
                  render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
                  render_annotations(graph, AnnotationSlot.SEQUENCING)))
    parts.extend(('<section id="sequencing-readout" class="sequencing-run">',
                  '<h2>Sequencing readout</h2>'))
    for name, terminal, summary, caption in plans:
        parts.append(f'<h3>{name}</h3>')
        parts.append(SequencingReadout(terminal, note=summary, caption=caption).render_library(graph))
    parts.append('</section>')
    parts.extend(('<details><summary>Guide provenance and oligos 10x does not print</summary>',
                  info(model.CAVEAT), '</details>',
                  '<details><summary>Multiome oligo orders</summary><seq>',
                  *oligo_rows(model.oligos()), '</seq></details>', '</div>'))
    return '\n'.join(parts)


if __name__ == '__main__':
    OUT.write_text(render(), encoding='utf-8')
    print(f'wrote {OUT}')
