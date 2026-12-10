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
from protocol_views import deposited_read_layouts, handoff_section, render_annotations, sequencing_limitation
import seqprimers as sp
import dogma_seq as model

OUT = HERE.parent / "dogma-seq.html"


def render():
    graph = model.protocol_graph().require_publishable()
    parts = [head(model.TITLE), '<div class="wrap" data-protocol-complete="true">',
             f'<h1>{model.TITLE}</h1>',
             f'<p class="research-notes"><a href="{model.NOTES}">Research notes</a></p>',
             info(model.SOURCE),
             '<h2 id="sequencing-readout">Sequencing readout</h2>',
             f'<p>{model.SUMMARY}</p>',
             '<p>The matched digitonin-control deposits contain two RNA blocks, three ATAC '
             'blocks and two antibody-tag blocks. The lengths describe archived data. '
             'Instrument cycle settings remain open.</p>']
    primer_details = []
    read_tables = []
    terminals = ("rna_library", "atac_library", "adt_library")
    readings = zip(terminals, model.FINAL_LIBRARIES, strict=True)
    for number, (terminal, (heading, _, _, caption, intro)) in enumerate(readings, start=1):
        plan = graph.sequencing[terminal]
        library = plan.library
        unknown = tuple(segment.name + "'" for segment in library if segment.is_role_token())
        parts.extend((f'<h3 id="sequencing-library-{number}">{heading}</h3>', info(intro)))
        if terminal == "rna_library":
            parts.append(info("For TT Set A, the DOGMA-seq-cited CG000338 Rev A guide "
                              "draws a 25-base P5 flank, and CG000317 Rev E draws 29 bases. "
                              "This library follows CG000338 Rev A."))
        if terminal == "atac_library":
            parts.append('<p>The i7 end carries a sample index.</p>')
        parts.append(panel(duplex_rows(library, label="library", unpaired=unknown),
                           cls="long", caption=caption))
        lengths = " / ".join(str(length) for _, length in plan.deposited_reads[0].reads)
        parts.append(f'<p>Deposited block lengths in order for the digitonin control are '
                     f'{lengths} bases.</p>')
        read_tables.extend((f'<h3>{heading}</h3>',
                            sp.read_content_table(library, plan.primers, plan.read_lengths,
                                                  plan.read_uses, plan.acquired_roles,
                                                  acquisition_unspecified=plan.acquisition_unspecified,
                                                  unassigned_roles=plan.unassigned_roles,
                                                  unplaced_reads=plan.unplaced_reads,
                                                  read_length_basis=plan.read_length_basis)))
        primer_details.extend((f'<details><summary>{heading} primer placements and archive evidence</summary>',
                               sequencing_limitation(plan), deposited_read_layouts(plan),
                               sp.section(library, plan.primers, required_roles=plan.required_roles,
                                          read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                                          show_read_content=False,
                                          acquisition_unspecified=plan.acquisition_unspecified,
                                          unassigned_roles=plan.unassigned_roles,
                                          unplaced_reads=plan.unplaced_reads,
                                          read_length_basis=plan.read_length_basis),
                               '</details>'))
    parts.extend((handoff_section(graph),
                  '<h2>From a shared gel bead to the RNA library</h2>',
                  info("In the GEM, the RNA bead primer copies polyadenylated transcripts and "
                       "TotalSeq-A tags, while transposed DNA receives the bead's ATAC barcode. "
                       "The tag additive enriches tag copies during joint preamplification. "
                       "The recovered pool splits for cDNA preparation, ATAC indexing and "
                       "SI-PCR/RPI-x tag indexing."),
                  render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
                  workflow_panel(workflow_from_protocol_graph(
                      graph, 'rna_library', stop_steps=frozenset({'partition'}),
                      omit_unchanged=frozenset({'silane_cleanup', 'purify_preamp', 'recover_rna_ligation',
                                                'rna_allocate_qc'})),
                      caption='From GEM barcoding through joint preamplification to the indexed cDNA'),
                  '<details><summary>ATAC library from preamplified material</summary>',
                  workflow_panel(workflow_from_protocol_graph(
                      graph, 'atac_library', stop_steps=frozenset({'purify_preamp'}),
                      omit_unchanged=frozenset({'atac_allocate_qc'})),
                      caption='From the ATAC aliquot to the indexed accessible-DNA library'),
                  '</details>',
                  '<details><summary>Antibody-tag library from preamplified material</summary>',
                  workflow_panel(workflow_from_protocol_graph(
                      graph, 'adt_library', stop_steps=frozenset({'purify_preamp'}),
                      omit_unchanged=frozenset({'adt_allocate_qc'})),
                      caption='From the tag aliquot to the indexed antibody-tag library'),
                  '</details>',
                  '<details><summary>Full assay preparation and material outcomes</summary>',
                  protocol_graph_panels(graph, collapse_precursors=True), '</details>',
                  '<details><summary>Compatible read layouts for the three libraries</summary>',
                  *read_tables, '</details>',
                  render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
                  render_annotations(graph, AnnotationSlot.SEQUENCING),
                  *primer_details,
                  '<details><summary>Vendor appendix provenance and inferred TotalSeq-A conjugate layout</summary>',
                  render_annotations(graph, AnnotationSlot.INTRO), info(model.CAVEAT), '</details>',
                  '<details><summary>DOGMA-seq oligo orders</summary><seq>',
                  *oligo_rows(model.oligos()), '</seq></details>', '</div>'))
    return '\n'.join(parts)


if __name__ == '__main__':
    OUT.write_text(render(), encoding='utf-8')
    print(f'wrote {OUT}')
