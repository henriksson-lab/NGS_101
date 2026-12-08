#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations, sequencing_limitation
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
             info(model.SUMMARY)]
    primer_details = []
    readings = zip(("rna_library", "multi_rna_library", "atac_size_clean"),
                   model.FINAL_LIBRARIES, strict=True)
    for number, (terminal, (heading, _, _, caption, _)) in enumerate(readings, start=1):
        plan = graph.sequencing[terminal]
        library = plan.library
        unknown = tuple(segment.name + "'" for segment in library if segment.is_role_token())
        parts.extend((f'<h3 id="sequencing-library-{number}">{heading}</h3>',
                      panel(duplex_rows(library, label="library", unpaired=unknown),
                            cls="long", caption=caption),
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
                  render_annotations(graph, AnnotationSlot.INTRO),
                  '<h2>From droplet barcodes to aliquot-indexed libraries</h2>',
                  info("The separately prepared RNA-only material acquires its droplet barcode during "
                       "reverse transcription and its aliquot index through the source P5 primer. "
                       "In the paired Multiome route, transposed DNA and cDNA share a GEM and "
                       "are preamplified together. Both library preparation aliquots receive "
                       "mixed material. RNA indexes at i5, while ATAC indexes at i7."),
                  render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
                  protocol_graph_panels(graph, collapse_precursors=True, first_view=(
                      ('rna_copied', 'rna_gem'),
                      ('rna_cdna', 'rna_silane_clean'),
                      ('rna_library', 'rna_sub_library_cdna_pool'),
                      ('multi_copied', 'multi_gem_prepared'),
                      ('multi_preamp', 'multi_silane_clean'),
                      ('multi_rna_library', 'multi_rna_aliquot'),
                      ('atac_size_clean', 'multi_preamp_cleanup_clean'),
                  )),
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
