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
from seqprimers import read_spec_table, section
import chem as model

OUT = HERE.parent / 'mars-seq2-0.html'


def render():
    graph = model.protocol_graph().require_publishable()
    plan = graph.sequencing['nextseq_library']
    unknown = tuple(segment.name + "'" for segment in plan.library if segment.is_role_token())
    return '\n'.join((
        head(model.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{model.TITLE}</h1>',
        f'<p class="research-notes"><a href="{model.NOTES}">Research notes</a></p>',
        '<p><a href="https://doi.org/10.1038/s41596-019-0164-4">Published MARS-seq2.0 protocol</a></p>',
        handoff_section(graph),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table(model.READ_SPECS, model.READ_SPECS_NOTE),
        panel(duplex_rows(plan.library, unpaired=unknown), caption=model.FINAL_CAPTION),
        info('The diagram follows Table 2 and the Step 62 NextSeq schedule. Supplementary '
             'Information shows a different historical design with three initial bases on '
             'Read 1 and five trailing bases on Read 2.'),
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From the barcoded RNA to the indexed cDNA library</h2>',
        info('RT1 adds the well barcode and UMI to each cell’s cDNA. T7 transcription '
             'copies those identifiers into RNA. Ligation adds the pool barcode before RT2 '
             'and the two sequential PCR primer extensions. The recovered libraries are pooled for sequencing.'),
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ('ligate_pool_adapter_out', 'fragment_cleanup_out'),
            ('library', 'ligation_cleanup_out'),
        )),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '<details><summary>TruSeq sequencing-primer compatibility</summary>',
        section(plan.library, plan.primers, required_roles=plan.required_roles,
                read_lengths=plan.read_lengths, read_uses=plan.read_uses, show_read_content=False),
        '</details>',
        '<details><summary>MARS-seq2.0 oligo orders</summary><seq>',
        *oligo_rows(model.oligos()), '</seq></details>', '</div>',
    ))


if __name__ == '__main__':
    OUT.write_text(render(), encoding='utf-8')
    print(f'wrote {OUT}')
