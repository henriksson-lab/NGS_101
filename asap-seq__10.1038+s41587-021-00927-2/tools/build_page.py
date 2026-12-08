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
import asap_seq as model

OUT = HERE.parent / "asap-seq.html"


def render():
    graph = model.protocol_graph().require_publishable()
    parts = [head(model.TITLE), '<div class="wrap" data-protocol-complete="true">',
             f'<h1>{model.TITLE}</h1>',
             f'<p class="research-notes"><a href="{model.NOTES}">Research notes</a></p>',
             info(model.SOURCE),
             '<h2 id="sequencing-readout">Sequencing readout</h2>',
             info("These are compatible primer layouts for accessible DNA and TotalSeq-A "
                  "antibody tags. Both layouts read the cell barcode in i5. The "
                  "acquired cycle counts are unassigned.")]
    primer_details = []
    terminals = ("atac_library", "adt_library")
    readings = zip(terminals, model.FINAL_LIBRARIES, strict=True)
    for number, (terminal, (heading, _, _, caption, intro)) in enumerate(readings, start=1):
        plan = graph.sequencing[terminal]
        library = plan.library
        unknown = tuple(segment.name + "'" for segment in library if segment.is_role_token())
        parts.extend((f'<h3 id="sequencing-library-{number}">{heading}</h3>',
                      info(intro), panel(duplex_rows(library, label="library", unpaired=unknown),
                                         cls="long", caption=caption),
                      sp.read_content_table(library, plan.primers, plan.read_lengths,
                                            plan.read_uses, plan.acquired_roles,
                                            acquisition_unspecified=plan.acquisition_unspecified,
                                            unassigned_roles=plan.unassigned_roles,
                                            unplaced_reads=plan.unplaced_reads,
                                            read_length_basis=plan.read_length_basis),
                      sequencing_limitation(plan)))
        primer_details.extend((f'<details><summary>{heading} sequencing primer placements</summary>',
                               sp.section(library, plan.primers, required_roles=plan.required_roles,
                                          read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                                          show_read_content=False,
                                          acquisition_unspecified=plan.acquisition_unspecified,
                                          unassigned_roles=plan.unassigned_roles,
                                          unplaced_reads=plan.unplaced_reads,
                                          read_length_basis=plan.read_length_basis),
                               '</details>'))
    parts.extend((handoff_section(graph),
                  render_annotations(graph, AnnotationSlot.INTRO),
                  '<h2>From GEM barcode transfer to separate ATAC and tag libraries</h2>',
                  info("The blocked BOA bridge templates extension of the TotalSeq-A tag, adding "
                       "the Read 1N handle and UBI. The ATAC bead primer then transfers the cell "
                       "barcode to the extended tag and the chromatin fragments. The retained ATAC "
                       "fraction goes to Sample Index PCR. For the tag route shown, the short-tag "
                       "SPRI eluate combines with the reserved silane aliquot before tag indexing. "
                       "The Methods also allow either tag fraction alone."),
                  render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
                  protocol_graph_panels(graph, collapse_precursors=True, first_view=(
                      ('barcoded', 'occupied'),
                      ('atac_library', 'spri_input'),
                      ('adt_library', 'spri_supernatant'),
                  )),
                  render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
                  render_annotations(graph, AnnotationSlot.SEQUENCING),
                  *primer_details,
                  '<details><summary>ATAC guide revisions and inferred TotalSeq-A conjugate layout</summary>',
                  info(model.CAVEAT), '</details>',
                  '<details><summary>ASAP-seq oligo orders</summary><seq>',
                  *oligo_rows(model.oligos()), '</seq></details>', '</div>'))
    return '\n'.join(parts)


if __name__ == '__main__':
    OUT.write_text(render(), encoding='utf-8')
    print(f'wrote {OUT}')
