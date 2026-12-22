#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, handoff_section, render_annotations
import chem as model

OUT = HERE.parent / 'limca.html'


def render():
    graph = model.protocol_graph().require_publishable()
    parts = [head(model.TITLE), '<div class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true">',
             f'<h1>{model.TITLE}</h1>',
             f'<p class="research-notes"><a href="{model.NOTES}">Research notes</a></p>',
             info(model.SOURCE),
             '<p>The cytoplasmic and nuclear fractions of one cell supply separate '
             'libraries. Experimental labels pair them to the same cell.</p>',
             '<p><a href="#sequencing-readout">Sequencing readout</a></p>',
             render_annotations(graph, AnnotationSlot.INTRO)]
    parts.extend((
        '<h2>From one cell to separate RNA and contact libraries</h2>',
        '<p>Template switching adds the handle used to amplify cDNA from '
        'the cytoplasmic supernatant. TruePrep tagmentation and index PCR '
        'prepare those fragments for the RNA pool. In the nuclear pellet, '
        'NlaIII cleavage and proximity ligation create contact molecules. '
        'META tagging and DM indexing prepare them for the separate nuclear pool.</p>',
        info('The defining paper and cited v1 protocol differ in the cytoplasmic RNA preheat '
             'and size selection. The workflow follows the defining paper where the values differ. '
             'The printed META transfer strand pairs across 13 bases of the 19-base companion.'),
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ('rna_library', 'cytoplasm'),
            ('dna_library', 'permeabilize_out'),
        )),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '<h3>Cytoplasmic RNA library</h3>',
        SequencingReadout(
            'rna_library', caption='Representative UDP0001 cytoplasmic library with both physical ends',
            reads=tuple(SourceRead(role, 150, 'Transcript-derived sequence', 'include')
                        for role in graph.sequencing['rna_library'].acquired_roles),
        ).render_library(graph),
        '<h3>Nuclear contact library</h3>',
        SequencingReadout(
            'dna_library', caption='Nuclear contact library with inferred DM-family ends',
            note='The named DM families supply the inferred P5 and P7 ends in the final PCR. '
                 'Candidate sequencing primers enter opposite META tags. Native mosaic-to-insert '
                 'junctions and occupied primers remain open.',
            reads=(SourceRead('Read 1', 150, 'Technical META sequence and one genomic contact end', 'include'),
                   SourceRead('Read 2', 150, 'Opposite technical META sequence and genomic contact end', 'include')),
        ).render_library(graph),
        f'<p>The <a href="{model.DM_ORDERS_URL}">DM-family order record</a> supplies fixed arms and '
        'eight-base index positions for the primer names in the cited procedure. '
        'The sample’s index members and acquired index cycles remain open.</p>',
        '<p>The <a href="https://github.com/zhang-jiankun/LiMCA/blob/9633ae518ab250dccadda286ffe5c9ec99a116be/LiMCA_for_diploid.sh#L88-L94">'
        'published analysis script</a> runs META-aware trimming on the paired inputs before mapping. '
        'The program searches both mates for mosaic sequence and retains the removed prefix as a tag. '
        'The deposited files’ earlier trimming remains unassigned.</p>',
        '</section>',
        handoff_section(graph),
        '<details><summary>Dip-C and METATAC transfer duplexes and the LiMCA workbook</summary>',
        '<p>The cited Dip-C protocol prints a 19-base mosaic end on the transfer strand. '
        'Each of its 20 orders starts with the corresponding LiMCA workbook entry and '
        'continues for six bases. The LiMCA workbook labels its shorter entries as '
        'transposons. The loaded LiMCA register remains open.</p>',
        panel(model.dipc_meta_adapter().rows(), caption='Dip-C Supplementary Note 3, full transfer duplex'),
        '<p>METATAC, which the LiMCA protocol cites for transposome assembly, prints the same '
        'convention in its Dataset S1: each transposon is a META tag followed by the full 19-base '
        'mosaic end, paired with a 5′-phosphorylated 19-base mosaic-end strand, while its first '
        'PCR primers stop after 13 mosaic bases. Its 16 tags, cell barcodes and META16-ADP primers '
        'belong to the METATAC library and are not used by LiMCA.</p>',
        panel(model.metatac_meta_adapter().rows(), caption='METATAC Dataset S1 transposon convention, one representative tag'),
        '</details>',
        '<details><summary>LiMCA oligo orders</summary><seq>',
        *oligo_rows(model.oligos()), '</seq></details>', '</div>',
    ))
    return '\n'.join(parts)


if __name__ == '__main__':
    OUT.write_text(render(), encoding='utf-8')
    print(f'wrote {OUT}')
