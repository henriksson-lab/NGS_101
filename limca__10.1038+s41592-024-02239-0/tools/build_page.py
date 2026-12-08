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
from seqprimers import read_spec, read_spec_table
import chem as model

OUT = HERE.parent / 'limca.html'


def render():
    graph = model.protocol_graph().require_publishable()
    parts = [head(model.TITLE), '<div class="wrap" data-protocol-complete="true">',
             f'<h1>{model.TITLE}</h1>',
             f'<p class="research-notes"><a href="{model.NOTES}">Research notes</a></p>',
             info(model.SOURCE), handoff_section(graph),
             '<h2 id="sequencing-readout">Sequencing readout</h2>',
             read_spec_table((
                 read_spec('Read 1', 150, 'Cytoplasmic library: transcript sequence. Nuclear library: one genomic contact end.', 'include'),
                 read_spec('Read 2', 150, 'Cytoplasmic library: transcript sequence. Nuclear library: the other contact end.', 'include'),
                 read_spec('Index 1 (i7)', 'unassigned', 'The native index acquisition is unassigned.', 'undetermined'),
                 read_spec('Index 2 (i5)', 'unassigned', 'The native index acquisition is unassigned.', 'undetermined'),
             ), 'The RNA library uses UDP indexes. The nuclear library uses DM5xx/DM7xx indexes and META amplification tags.'),
             info('Separate tube labels link the two libraries to the same cell. The native index '
                  'acquisition schedule and loaded sequencing primers remain unassigned.'),
             render_annotations(graph, AnnotationSlot.INTRO)]
    for key, title, caption in (
        ('rna_library', 'Cytoplasmic RNA library regions', 'Source-defined RNA library regions with unassigned junctions'),
        ('dna_library', 'Nuclear contact library regions', 'Source-defined META and DM library regions with unassigned junctions'),
    ):
        library = graph.sequencing[key].library
        unknown = tuple(segment.name + "'" for segment in library if segment.is_role_token())
        parts.extend((f'<h3>{title}</h3>', panel(duplex_rows(library, unpaired=unknown), caption=caption)))
    parts.extend((
        '<h2>From one cell to separate RNA and contact libraries</h2>',
        info('The supernatant supplies cytoplasmic RNA. Template switching introduces the cDNA '
             'handle before amplification, and TruePrep tagmentation precedes RNA indexing. '
             'In the nuclear pellet, NlaIII cleavage and proximity ligation join the genomic '
             'contact ends before META tagging and nuclear-library indexing.'),
        info('The defining paper and cited v1 protocol differ in the cytoplasmic RNA preheat '
             'and size selection. The workflow follows the defining paper where the values differ. '
             'The printed META transfer strand pairs across 13 bases of the 19-base companion.'),
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ('switch_out', 'cytoplasm'),
            ('rna_index_out', 'rna_tagment_input'),
            ('ligate_out', 'permeabilize_out'),
            ('dna_index_out', 'lyse_out'),
        )),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '<details><summary>LiMCA oligo orders</summary><seq>',
        *oligo_rows(model.oligos()), '</seq></details>', '</div>',
    ))
    return '\n'.join(parts)


if __name__ == '__main__':
    OUT.write_text(render(), encoding='utf-8')
    print(f'wrote {OUT}')
