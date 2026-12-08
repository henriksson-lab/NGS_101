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
import dogma_seq as model

OUT = HERE.parent / "dogma-seq.html"


def render():
    graph = model.protocol_graph().require_publishable()
    parts = [head(model.TITLE), '<div class="wrap" data-protocol-complete="true">',
             f'<h1>{model.TITLE}</h1>',
             f'<p class="research-notes"><a href="{model.NOTES}">Research notes</a></p>',
             info(model.SOURCE),
             '<h2 id="sequencing-readout">Sequencing readout</h2>',
             info("These are compatible primer layouts for the three library structures. The "
                  "acquired cycle counts are unassigned.")]
    primer_details = []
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
        parts.extend((panel(duplex_rows(library, label="library", unpaired=unknown),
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
                  '<h2>From a shared gel bead to three libraries</h2>',
                  info("In the GEM, the RNA bead primer copies polyadenylated transcripts and "
                       "TotalSeq-A tags, while transposed DNA receives the bead's ATAC barcode. "
                       "The tag additive enriches tag copies during joint preamplification. "
                       "The recovered pool splits for cDNA preparation, ATAC indexing and "
                       "SI-PCR/RPI-x tag indexing."),
                  render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
                  protocol_graph_panels(graph, collapse_precursors=True, first_view=(
                      ('barcoded', 'occupied'),
                      ('preamplified', 'recovered'),
                      ('rna_library', 'cdna_aliquot'),
                      ('atac_library', 'preamp_eluate'),
                      ('adt_library', 'preamp_eluate'),
                  )),
                  render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
                  render_annotations(graph, AnnotationSlot.SEQUENCING),
                  *primer_details,
                  '<details><summary>Vendor appendix provenance and inferred TotalSeq-A conjugate layout</summary>',
                  info(model.CAVEAT), '</details>',
                  '<details><summary>DOGMA-seq oligo orders</summary><seq>',
                  *oligo_rows(model.oligos()), '</seq></details>', '</div>'))
    return '\n'.join(parts)


if __name__ == '__main__':
    OUT.write_text(render(), encoding='utf-8')
    print(f'wrote {OUT}')
