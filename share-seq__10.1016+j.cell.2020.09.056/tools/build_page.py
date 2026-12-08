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
             '<p><strong>RNA.</strong> Read 1 maps the transcript. Read 2 carries the UMI and '
             'the dT tract used to check the read.</p>',
             '<p><strong>ATAC.</strong> Read 1 and Read 2 map opposite ends of accessible DNA.</p>',
             '<p>For both libraries, <strong>Index 1</strong> carries the three cell barcodes '
             'that link RNA and ATAC from the same cell. <strong>Index 2</strong> identifies the '
             'Ad1 sub-library. Primer placements are inferred from the matching Nextera sites.</p>',
             render_annotations(graph, AnnotationSlot.INTRO)]
    for index, (heading, plan, caption) in enumerate((
        ('Final RNA library', rna, 'RNA-derived cDNA after Read 1-side tagmentation and Ad1/P7 PCR'),
        ('Final ATAC library', atac, 'Accessible-DNA fragment after Ad1/P7 PCR'),
    ), start=1):
        parts.extend((f'<h3 id="sequencing-library-{index}">{heading}</h3>',
                      panel(duplex_rows(plan.library), caption=caption)))
    parts.extend(('<h2>From the shared barcode chain to the RNA library</h2>',
                  '<p>Three hybridization rounds assemble barcodes on the common anchor. '
                  'One ligation seals the barcode chain. Streptavidin then retains the biotin-tagged '
                  'cDNA while ATAC DNA continues in the supernatant. The retained cDNA is template-switched '
                  'and amplified before RNA-library tagmentation.</p>',
                  render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
                  workflow_panel(workflow_from_protocol_graph(
                      graph, 'rna_branch', stop_steps=frozenset({'wash_rt'}),
                      omit_unchanged=frozenset({'wash_hybridizations', 'wash_ligation', 'quench_release'})),
                      caption='From shared barcode assembly to the affinity-separated RNA and ATAC fractions'),
                  workflow_panel(workflow_from_protocol_graph(
                      graph, 'rna_amplified', stop_steps=frozenset({'sample_cdna'}),
                      omit_unchanged=frozenset({'rna_zymo'})),
                      caption='From amplified RNA-derived cDNA to the indexed library'),
                  '<details><summary>Full barcode assembly, cDNA recovery and material outcomes</summary>',
                  protocol_graph_panels(graph, collapse_precursors=True), '</details>',
                  '<details><summary>ATAC library from the affinity supernatant</summary>',
                  workflow_panel(workflow_from_protocol_graph(
                      graph, 'atac_amplified', stop_steps=frozenset({'affinity_split'}),
                      omit_unchanged=frozenset({'atac_minelute', 'atac_qc_split'})),
                      caption='From the released ATAC fraction to the indexed amplicon'),
                  '</details>',
                  '<details><summary>NextSeq and NovaSeq read settings and processing</summary>',
                  read_spec_table((
                      read_spec('Read 1', 30, 'RNA: transcript sequence. ATAC: one end of the accessible-DNA fragment.', 'include'),
                      read_spec('Index 1 (i7)', 99, 'Three 8-base cell barcodes with intervening arms in both libraries.', 'extract'),
                      read_spec('Index 2 (i5)', 8, 'Ad1 sub-library barcode in both libraries.', 'demultiplex'),
                      ReadContent('Read 2', '30', 'RNA: 10-base UMI, then the dT tract. ATAC: the other fragment end.',
                                  'RNA extracts the UMI. ATAC includes the mate.'),
                  ), 'Published NextSeq cycle allocation for the RNA and ATAC libraries.'),
                  info('The published NovaSeq alternative uses 50-base mates with the same 99- and 8-cycle '
                       'index reads. RNA processing checks the dT tract at raw Read 2 bases 11–16 and '
                       'uses processed Read 1 for transcript alignment.'), '</details>',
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
