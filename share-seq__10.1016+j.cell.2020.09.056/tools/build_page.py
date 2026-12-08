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
from seqprimers import ReadContent, read_spec, read_spec_table, section
import share_seq as model

OUT = HERE.parent / "share-seq.html"


def render():
    graph = model.protocol_graph().require_publishable()
    rna = graph.sequencing["rna_library"]
    atac = graph.sequencing["atac_library"]
    parts = [head(model.TITLE), '<div class="wrap" data-protocol-complete="true">',
             f'<h1>{model.TITLE}</h1>',
             f'<p class="research-notes"><a href="{model.NOTES}">Research notes</a></p>',
             info(model.SOURCE), handoff_section(graph),
             '<h2 id="sequencing-readout">Sequencing readout</h2>',
             read_spec_table((
                 read_spec('Read 1', 30, 'RNA: transcript sequence. ATAC: one end of the accessible-DNA fragment.', 'include'),
                 read_spec('Index 1 (i7)', 99, 'Three 8-base cell barcodes with intervening arms in both libraries.', 'extract'),
                 read_spec('Index 2 (i5)', 8, 'Ad1 sub-library barcode in both libraries.', 'demultiplex'),
                 ReadContent('Read 2', '30', 'RNA: 10-base UMI, then the dT tract. ATAC: the other fragment end.',
                             'RNA extracts the UMI. ATAC includes the mate.'),
             ), 'Published NextSeq cycle allocation for the RNA and ATAC libraries.'),
             info('The figures use the published NextSeq schedule. The published NovaSeq alternative uses '
                  '50-base mates with the same 99- and 8-cycle index reads. The RNA workflow checks the dT '
                  'tract at raw Read 2 bases 11–16 and uses processed Read 1 for transcript alignment. '
                  'The primer placements are inferred from the matching Nextera sites.'),
             render_annotations(graph, AnnotationSlot.INTRO)]
    for index, (heading, plan, caption) in enumerate((
        ('Final RNA library', rna, 'RNA-derived cDNA after Read 1-side tagmentation and Ad1/P7 PCR'),
        ('Final ATAC library', atac, 'Accessible-DNA fragment after Ad1/P7 PCR'),
    ), start=1):
        parts.extend((f'<h3 id="sequencing-library-{index}">{heading}</h3>',
                      panel(duplex_rows(plan.library), caption=caption)))
    parts.extend(('<h2>Shared cell barcodes and the two library branches</h2>',
                  info('Three ligation rounds tag the common anchor. Streptavidin retains the biotin-tagged '
                       'RNA-derived cDNA, while ATAC DNA continues in the supernatant. Template switching '
                       'and cDNA amplification precede RNA-library tagmentation. The template-switch and '
                       'gap-fill structures are inferred.'),
                  render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
                  protocol_graph_panels(graph, first_view=(
                      ('sealed', 'wash_rt_retained'),
                      ('rna_amplified', 'cdna_input'),
                      ('atac_amplified', 'atac_branch'),
                  )),
                  render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
                  render_annotations(graph, AnnotationSlot.SEQUENCING)))
    for title, plan in (('RNA primer placements', rna), ('ATAC primer placements', atac)):
        parts.extend((f'<details><summary>{title}</summary>', section(
            plan.library, plan.primers, required_roles=plan.required_roles,
            read_lengths=plan.read_lengths, read_uses=plan.read_uses, show_read_content=False), '</details>'))
    parts.extend(('<details><summary>SHARE-seq oligo orders</summary><seq>',
                  *oligo_rows(model.oligos()), '</seq></details>', '</div>'))
    return '\n'.join(parts)


if __name__ == '__main__':
    OUT.write_text(render(), encoding='utf-8')
    print(f'wrote {OUT}')
