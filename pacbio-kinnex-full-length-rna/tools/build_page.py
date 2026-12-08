#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import kinnex as K
import seqprimers as sp
from chemdraw import annotation_rows, panel, protocol_graph_panels, strand_row
from dumbbell import dumbbell_rows
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations
OUT=H.parent/"kinnex-full-length-rna.html"

def render():
    cycle=K.polymerase_cycle()
    graph=K.protocol_graph()
    plan = graph.sequencing["sequencing_library"]
    role, = plan.acquired_roles
    handling = plan.read_uses[role]
    acquired_read = sp.ReadContent(
        role, str(plan.read_lengths.get(role, "not fixed")),
        "Repeated passes around the SMRTbell array",
        sp.READ_USES.get(handling, handling),
    )
    parts=[head(K.TITLE),'<div class="wrap" data-protocol-complete="true">',f'<h1>{K.TITLE}</h1>',
           '<p class="research-notes"><a href="01_kinnex-full-length-rna.html">Research notes</a></p>',
           info(K.SOURCE),info(K.SUMMARY)]
    parts.extend(['<h2>Sequencing readout</h2>',
                  sp.read_spec_table([acquired_read],
                      'The number of polymerase passes depends on the molecule and recording time.'),
                  '<p>HiFi consensus is formed before segmentation. Seven ordered junctions '
                  'delimit eight cDNA inserts. The exact native primer site and extension '
                  'direction remain unresolved.</p>',
                  panel(dumbbell_rows(K.SMRTBELL), cls="long",
                        caption="INFERRED — eight-cDNA SMRTbell array with matching terminal barcodes"),
                  '<p>One six-base index identifies the library at both terminal adapters. '
                  'The named internal motifs guide segmentation; they do not assign complete '
                  'physical primer orders or exact ligating ends.</p>',
                  '<h2>From full-length cDNA to the retained eight-insert array</h2>',
                  '<p>Template switching installs a distal PCR handle. Eight parallel '
                  'Kinnex PCRs add distinct segmentation ends. Digestion exposes complementary '
                  'ends for ordered assembly and terminal-adapter ligation. '
                  'Nuclease treatment enriches complete arrays.</p>',
                  protocol_graph_panels(
                      graph, cls="long", collapse_precursors=True,
                      first_view=(("full_length_cdna", "first_strand"),
                                  ("amplified_cdna", "full_length_clean"),
                                  ("oriented_1", "tube_1_template"),
                                  ("closed_array", "array_input"),
                                  ("digested", "repaired_clean")),
                  ),
                  '<details><summary>Source-known index, segmentation and trimming references</summary>',
                  info(K.CAVEAT),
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
        '<p>Rev09 section 7 names the Kinnex sequencing primer. Its bases and its exact '
        'terminal-adapter binding site remain unresolved.</p>',
        '<h2>Illustrative polymerase circuit</h2>',
        panel([strand_row(cycle), *annotation_rows(cycle)], cls="long",
              caption="INFERRED — one schematic polymerase circuit traverses the eight-insert "
                      "array in both orientations."),
        '</details>', '</div>'])
    return '\n'.join(parts)

if __name__=='__main__': OUT.write_text(render(),encoding='utf-8'); print(f'wrote {OUT}')
