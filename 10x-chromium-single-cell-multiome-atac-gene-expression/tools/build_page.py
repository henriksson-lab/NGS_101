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
import multiome as model

OUT = HERE.parent / "multiome.html"


def render():
    graph = model.protocol_graph().require_publishable()
    plans = (
        ("Gene expression", graph.sequencing["gex_retained_library"],
         "Read 1 carries the 16-base GEM barcode and 12-base UMI. Read 2 gives the transcript. Both index reads identify the sample.",
         "Rev G gene-expression library"),
        ("Chromatin accessibility", graph.sequencing["atac_retained_library"],
         "Read 1 and Read 2 map accessible DNA. Index 1 identifies the sample. In the standard recipe, Index 2 reads an eight-base spacer and the 16-base GEM barcode.",
         "Rev G ATAC library"),
    )
    parts = [head(model.TITLE), '<div class="wrap" data-protocol-complete="true">',
             f'<h1>{model.TITLE}</h1>',
             f'<p class="research-notes"><a href="{model.NOTES}">Research notes</a></p>',
             info(model.SOURCE), handoff_section(graph),
             '<h2 id="sequencing-readout">Sequencing readout</h2>',
             info('The two libraries share a 16-base GEM barcode.')]
    for number, (name, plan, summary, caption) in enumerate(plans, start=1):
        parts.extend((f'<h3 id="sequencing-library-{number}">{name}</h3>', info(summary),
                      panel(duplex_rows(plan.library), caption=caption),
                      read_content_table(plan.library, plan.primers, plan.read_lengths,
                                         plan.read_uses, plan.acquired_roles,
                                         read_length_basis=plan.read_length_basis),
                      info(plan.limitation)))
    parts.extend((render_annotations(graph, AnnotationSlot.INTRO),
                  '<h2>From the barcoded GEM products to the two libraries</h2>',
                  info('Accessible chromatin is tagged before partitioning. RNA-derived cDNA '
                       'and tagged DNA acquire the same GEM barcode before joint '
                       'preamplification. The guide specifies the ATAC bead oligo and final '
                       'library, and leaves the barcode-joining mechanism open.'),
                  render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
                  protocol_graph_panels(graph, collapse_precursors=True, first_view=(
                      ('barcoded_gem', 'tagged_nucleus'),
                      ('preamp', 'recovered'),
                      ('gex_library', 'gex_fragmentation_input'),
                      ('atac_selected_library', 'atac_branch'),
                  )),
                  render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
                  render_annotations(graph, AnnotationSlot.SEQUENCING)))
    for name, plan, _, _ in plans:
        parts.extend((f'<details><summary>{name} sequencing-primer placement</summary>',
                      section(plan.library, plan.primers, required_roles=plan.required_roles,
                              read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                              read_length_basis=plan.read_length_basis, show_read_content=False),
                      '</details>'))
    parts.extend(('<details><summary>Guide provenance and unassigned oligo structures</summary>',
                  info(model.CAVEAT), '</details>',
                  '<details><summary>Multiome oligo orders</summary><seq>',
                  *oligo_rows(model.oligos()), '</seq></details>', '</div>'))
    return '\n'.join(parts)


if __name__ == '__main__':
    OUT.write_text(render(), encoding='utf-8')
    print(f'wrote {OUT}')
