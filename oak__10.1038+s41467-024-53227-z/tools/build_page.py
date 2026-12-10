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
import chem as model

OUT = HERE.parent / "oak.html"


def render():
    graph = model.protocol_graph().require_publishable()
    parts = [head(model.TITLE), '<div class="wrap" data-protocol-complete="true">',
             f'<h1>{model.TITLE}</h1>',
             f'<p class="research-notes"><a href="{model.NOTES}">Research notes</a></p>',
             info(model.SOURCE),
             '<h2 id="sequencing-readout">Sequencing readout</h2>',
             '<p>Droplet barcodes and aliquot indexes together distinguish cells that shared a droplet.</p>',
             '<p><strong>RNA.</strong> Read 1 supplies the droplet barcode and UMI. Read 2 maps '
             'the transcript. Index 1 identifies the library and Index 2 identifies the aliquot.</p>',
             '<p><strong>ATAC.</strong> Read 1 and Read 2 map accessible DNA. Index 1 supplies '
             'the aliquot index and Index 2 supplies droplet identity. In the retinal archive, '
             'the 24-base barcode is in FASTQ R2 between two 50-base genomic reads. '
             'The Methods report 49 cycles for the second genomic read.</p>']
    primer_details = []
    read_tables = []
    readings = zip(("rna_library", "multi_rna_library", "atac_size_clean"),
                   model.FINAL_LIBRARIES, strict=True)
    for number, (terminal, (heading, _, _, caption, _)) in enumerate(readings, start=1):
        plan = graph.sequencing[terminal]
        library = plan.library
        unknown = tuple(segment.name + "'" for segment in library if segment.is_role_token())
        parts.extend((f'<h3 id="sequencing-library-{number}">{heading}</h3>',
                      panel(duplex_rows(library, label="library", unpaired=unknown),
                            cls="long", caption=caption)))
        read_tables.extend((f'<h3>{heading}</h3>',
                            sp.read_spec_table(model.READ_SPECS[heading], model.READ_SPECS_NOTE)))
        if plan.primers:
            primer_details.extend((f'<details><summary>{heading} sequencing primer placements</summary>',
                                   sp.section(library, plan.primers, required_roles=plan.required_roles,
                                              read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                                              show_read_content=False,
                                              acquisition_unspecified=plan.acquisition_unspecified,
                                              unassigned_roles=plan.unassigned_roles,
                                              unplaced_reads=plan.unplaced_reads,
                                              read_length_basis=plan.read_length_basis),
                                   '</details>'))
    parts.append(sequencing_limitation(graph.sequencing["rna_library"]))
    parts.extend((handoff_section(graph),
                  '<h2>From a shared Multiome droplet to the RNA library</h2>',
                  '<p>Transposed DNA and cDNA acquire droplet barcodes in the same GEM and '
                  'are preamplified together. Both library preparation aliquots receive mixed material. '
                  'The Multiome RNA branch adds the aliquot index at i5.</p>',
                  '<p>The archived and publisher Methods name different preamplification part numbers. '
                  'The Multiome workflow keeps the primer mix unassigned. The Rev A RNA adapter drawings '
                  'agree at the ligating end and disagree on the distal C.</p>',
                  render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
                  workflow_panel(workflow_from_protocol_graph(
                      graph, 'multi_rna_library', stop_steps=frozenset({'multi_gem_oligo_release'}),
                      omit_unchanged=frozenset({'multi_gem_quench', 'multi_carrier_wash', 'multi_silane',
                                                'multi_preamp_cleanup', 'multi_rna_ligation_cleanup'})),
                      caption='From GEM barcoding to the indexed Multiome RNA library'),
                  '<details><summary>Multiome ATAC library from mixed preamplified material</summary>',
                  workflow_panel(workflow_from_protocol_graph(
                      graph, 'atac_size_clean', stop_steps=frozenset({'multi_preamp_cleanup'})),
                      caption='From a sibling aliquot to the indexed chromatin-accessibility library'),
                  '</details>',
                  '<details><summary>Independent RNA-only library</summary>',
                  workflow_panel(workflow_from_protocol_graph(
                      graph, 'rna_library', stop_steps=frozenset({'rna_partition'}),
                      omit_unchanged=frozenset({'rna_carrier_wash', 'rna_silane', 'rna_ligation_cleanup',
                                                'rna_allocate_final_qc'})),
                      caption='From RNA-only GEM barcoding to the pooled library'),
                  '</details>',
                  '<details><summary>Full droplet preparation and material outcomes</summary>',
                  protocol_graph_panels(graph, collapse_precursors=True), '</details>',
                  '<details><summary>RNA and ATAC read settings</summary>',
                  *read_tables, '</details>',
                  '<details><summary>Retinal aliquot 1 archive read lengths</summary>',
                  deposited_read_layouts(graph.sequencing["multi_rna_library"], "RNA"),
                  deposited_read_layouts(graph.sequencing["atac_size_clean"], "ATAC"),
                  info("Both deposits list NovaSeq 6000. The archive uses FASTQ R2 for the ATAC "
                       "barcode stream and FASTQ R3 for the opposite genomic end."),
                  '</details>',
                  '<details><summary>Published preamplification and adapter discrepancies</summary>',
                  render_annotations(graph, AnnotationSlot.INTRO), '</details>',
                  render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
                  render_annotations(graph, AnnotationSlot.SEQUENCING),
                  *primer_details,
                  '<details><summary>Fixation recipes and historical vendor end provenance</summary>',
                  info(model.CAVEAT), '</details>',
                  '<details><summary>OAK oligo orders</summary><seq>',
                  *oligo_rows(model.oligos()), '</seq></details>', '</div>'))
    return '\n'.join(parts)


if __name__ == '__main__':
    OUT.write_text(render(), encoding='utf-8')
    print(f'wrote {OUT}')
