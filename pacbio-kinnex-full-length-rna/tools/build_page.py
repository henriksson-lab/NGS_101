#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import kinnex as K
import seqprimers as sp
from chemdraw import annotation_rows, panel, protocol_graph_panels, strand_row
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations
OUT=H.parent/"kinnex-full-length-rna.html"

def render():
    cycle=K.polymerase_cycle()
    graph=K.protocol_graph()
    library = graph.materials["sequencing_library"]
    plan = graph.sequencing[library.id]
    role, = plan.acquired_roles
    handling = plan.read_uses[role]
    acquired_read = sp.ReadContent(
        role, str(plan.read_lengths.get(role, "not fixed")),
        "Repeated passes through both strands of the closed SMRTbell array",
        sp.READ_USES.get(handling, handling),
    )
    parts=[head(K.TITLE),'<div class="wrap" data-protocol-complete="true" '
                        'data-check-reaction-output-sequence="true">',f'<h1>{K.TITLE}</h1>',
           '<p class="research-notes"><a href="01_kinnex-full-length-rna.html">Research notes</a> · '
           '<a href="#sequencing-readout">Sequencing readout</a></p>',
           info(K.SOURCE),info(K.SUMMARY)]
    parts.extend(['<h2>From poly(A) RNA to the retained eight-insert array</h2>',
                  '<p>The RT primer binds endogenous poly(A) RNA. Template switching installs '
                  'a distal PCR handle. Eight parallel Kinnex PCRs add distinct segmentation ends. '
                  'The measured concentration of the cleaned pool sets the mass transferred for array formation. '
                  'Digestion exposes complementary '
                  'ends for ordered assembly and terminal-adapter ligation. '
                  'Nuclease treatment enriches complete arrays for the illustrated Revio SPRQ route.</p>',
                  protocol_graph_panels(
                      graph, cls="long", collapse_precursors=True,
                      first_view=(("full_length_cdna", "rna"),
                                  ("amplified_cdna", "full_length_clean"),
                                  ("oriented_1", "tube_1_template"),
                                  ("pooled_clean", "pooled_products"),
                                  ("array_input", "pooled_clean"),
                                  ("closed_array", "array_input"),
                                  ("digested", "repaired_clean"),
                                  ("polymerase_bound_library", "library"),
                                  ("post_binding_bead_fraction", "polymerase_bound_library"),
                                  ("post_binding_eluate", "post_binding_bead_fraction"),
                                  ("sequencing_library", "post_binding_eluate")),
                  ),
                  '<section id="sequencing-readout" class="sequencing-run">',
                  '<h2>Sequencing readout</h2>',
                  panel(library.state, cls="long",
                        caption="Revio SPRQ library with an A-side forward cap and a primed Q-side reverse cap"),
                  '<p>Kinnex sequencing primer 103-179-000 and Revio SPRQ polymerase are depicted near the outer Q loop, '
                  'beyond the terminal barcode. '
                  'Polymerase copies both strands of the eight-cDNA array as it traverses the '
                  'closed template. The exact hairpin sequences, sealed junctions and first '
                  'copied base remain open.</p>',
                  '<p>A 23 µL portion of the 26 µL loading dilution goes onto the SPRQ plate. '
                  'The dilution contains the Kinnex library and a separate sequencing control.</p>',
                  '<p>SMRT Link uses two adapter-calling sequences for this library type. '
                  'Molecule consensus yields array HiFi reads. Partial arrays can also yield HiFi reads, '
                  'and the read-segmentation report counts the full-array fraction. '
                  'Demultiplexing by the terminal cap barcode groups intact array reads '
                  'before segmentation. The cDNA sample barcode is used after segmentation. '
                  f'<a href="{K.SMRT_LINK_V25_3}#page=148">PacBio SMRT Link v25.3 guide</a> · '
                  '<a href="https://pacbio.cn/wp-content/uploads/SMRT-Link-Kinnex-full-length-RNA-troubleshooting-guide.pdf#page=3">'
                  'PacBio Kinnex troubleshooting guide, p. 1</a></p>',
                  sp.read_spec_table([acquired_read],
                      'HiFi consensus of the full array precedes segmentation at the ordered motifs.'),
                  '<p>PacBio released whole-array HiFi consensus reads and segmented cDNA reads '
                  'for the same 2024 UHRR Revio SPRQ movie. The historical release predates Rev09 '
                  'and leaves the physical cap and occupied Q primer register open. The Revio '
                  'format specification describes HiFi as the on-instrument insert consensus. '
                  '<a href="https://pacbiofileformats.readthedocs.io/en/13.1/Primer.html#bam-everywhere">'
                  'PacBio file format specification</a> · '
                  '<a href="https://downloads.pacbcloud.com/public/revio/2024Q4/RNA/'
                  'UHRR_kinnex_full_length/Revio_SPRQ_UHRR/">UHRR2024 HiFi file inventory</a></p>',
                  '<p>The two terminal adapters share one six-base library index. The '
                  f'published bcM0001 barcode core is <code>{K.KINNEX_TERMINAL_BARCODES["bcM0001"]}</code>. '
                  'Its exact strand '
                  'coordinates remain open. Each insert also carries the sample index '
                  'installed during Iso-Seq amplification (bc01 in the drawing).</p>',
                  '</section>',
                  '<details><summary>Source-known index, segmentation and trimming references</summary>',
                  info(K.CAVEAT),
                  '<p>The named Revio SPRQ package supplies distinct Standard and Kinnex '
                  'sequencing primers. The selected kit procedure uses the Kinnex primer '
                  'from that package. ' + K.REVIO_SPRQ_SOURCE + '</p>',
                  '<p>One barcoded cap pair supplies both the A-side and Q-side adapter. The '
                  'four paired stock part numbers are ' + ', '.join(K.KINNEX_CAP_STOCKS) + '. '
                  + K.CAP_STOCK_SOURCE + ' ' + K.PRIMER_SIDE_SOURCE + '</p>',
                  '<p>PacBio’s <a href="https://www.pacb.com/wp-content/uploads/Kinnex_barcoded_adapter_indexes.fasta_.zip">Kinnex index FASTA</a> prints the four terminal-adapter barcode cores: '
                  + ', '.join(f'{name} <code>{bases}</code>' for name,bases in K.KINNEX_TERMINAL_BARCODES.items()) + '. '
                  'Its <a href="https://downloads.pacbcloud.com/public/dataset/Kinnex-full-length-RNA/REF-MAS_adapters/MAS-Seq_Adapter_v3/mas8_primers.fasta">MAS8 FASTA</a> '
                  'provides the segmentation recognition motifs below; these short references do not establish full physical adapter or PCR-primer sequences.</p>',
                  '<p>' + ', '.join(f'{name} <code>{bases}</code>' for name,bases in K.MAS8_REFERENCE_MOTIFS.items()) + '</p>'])
    parts.append('<p>The <a href="https://www.pacb.com/wp-content/uploads/SMRT-Link-User-Guide-v13.1.pdf">SMRT Link v13.1 guide</a>, p. 101, gives the Iso-Seq v2 primer family. '
                 f'Example bc01 5′ trimming reference: <code>{K.ISOSEQ_V2_BC01_5P_REFERENCE}</code>; 3′ trimming reference: <code>{K.ISOSEQ_V2_3P_REFERENCE}</code>. '
                 'The chosen bc01–bc12 depends on the sample. Page 100 specifies that the 3′ reference excludes poly(T) and is reverse-complemented; these records are for primer removal, not full physical oligo ordering.</p>')
    parts.extend(['</details>',
        '<details><summary>Supporting molecular diagrams</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '<h2>Illustrative polymerase circuit</h2>',
        panel([strand_row(cycle), *annotation_rows(cycle)], cls="long",
              caption="The unrolled circuit starts at a drawing boundary and traverses both array strands."),
        '</details>', '</div>'])
    return '\n'.join(parts)

if __name__=='__main__': OUT.write_text(render(),encoding='utf-8'); print(f'wrote {OUT}')
