#!/usr/bin/env python3
"""Build the diagram-centric Drop-seq chemistry page."""
from __future__ import annotations
import sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE)); sys.path.insert(0,str(HERE.parents[1]/"lib"))
import drop_seq as D
import seqprimers as sp
from protocol_views import PrimerBindingSection
from chemdraw import Segment,duplex_rows,oligo,panel,protocol_graph_panels
from page import caveat,head,info
OUT=HERE.parent/"drop-seq.html"


def sg(name,top,tag=None,**kw): return Segment(name=name,top=top,tag=tag,**kw)


def oligos()->str:
    rows=[oligo("Barcoded Bead SeqB",D.bead_primer("SeqB"),five="5'-Bead-Linker-"),
          oligo("Barcoded Bead SeqA",D.bead_primer("SeqA"),five="5'-Bead-Linker-"),
          oligo("Template_Switch_Oligo",D.tso(),three="-3' (terminal rGrGrG)"),
          oligo("TSO_PCR",D.tso_pcr()),
          oligo("P5-TSO_Hybrid",D.p5_hybrid(),three="-3' (*A*C phosphorothioates)"),
          oligo("Nextera_N701",D.n701()),
          oligo("Read1CustomSeqB",[sg("spacer + handle + AC",D.custom_r1("SeqB"),"r1")]),
          oligo("Read1CustomSeqA",[sg("spacer + handle + ACGT",D.custom_r1("SeqA"),"r1")])]
    return "<h2>Key oligos</h2>\n"+info("Verbatim from Macosko et al. 2015 Supplemental Information, Table S6. Nextera_N702 and N703 differ from N701 only in the i7 window and were used for the three-condition species-contamination library.")+"<seq>\n"+"\n".join(rows)+"\n</seq>"


def discrepancies()->str:
    return ("<h2>Published discrepancies</h2>\n"+info(
        "<b>Read 1 versus read 2 for SeqB.</b> The Supplemental sequencing paragraph (Preparation of Drop-Seq cDNA Library for Sequencing) says Read1CustSeqA or Read1CustSeqB is used &ldquo;for priming of read 1&rdquo;, but the closing note on bead surface primers says &ldquo;to prime read 2 for Drop-Seq libraries produced using Barcoded Bead SeqB beads, Read1CustSeqB was used&rdquo;. Read1CustomSeqB ends on the SeqB bead constant and lands immediately before the cell barcode, so this page uses it as the Read 1 primer; the &ldquo;read 2&rdquo; wording is treated as a slip, which the authors have not confirmed.<br>"
        "<b>Oligo names.</b> The Supplemental Experimental Procedures call the oligos Template_Switch_PCR primer, P5_TSO_Hybrid and Read1CustSeqA/B, while Table S6 heads them TSO_PCR, P5-TSO_Hybrid and Read1CustomSeqA/B. Each name pair has one printed sequence; this page uses the Table S6 names."))


def sequencing_primers(graph)->str:
    seqb = sp.section(
        D.final_library(), D.seq_primers(), heading="SeqB libraries (retina replicates 4–7)",
        intro="NextSeq 500 with Read1CustomSeqB. The retina experiment acquired 20-base Read 1 and "
              "60-base Read 2. Its index acquisition remains unassigned.",
        required_roles=("Read 1", "Read 2"), unassigned_roles=D.UNASSIGNED_INDEX_ROLES,
        read_lengths={"Read 1": 20, "Read 2": 60},
        read_uses={"Read 1": "extract", "Read 2": "include"}, show_read_content=False,
    )
    seqa = PrimerBindingSection(
        terminal="nextseq_ready", title="Selected sequencing plan",
        heading="SeqA library (human–mouse experiment)",
        intro_html="The library carries N701 on P7 and the common P5 hybrid. The later inventor-lab "
                   "guide specifies an 8-base i7 read when multiplexing.",
        show_read_content=False,
    )
    return seqb + seqa.render(graph)


def render()->str:
    graph = D.protocol_graph()
    seqa = graph.sequencing["nextseq_ready"]
    seqb = D.final_library(variant="SeqB")
    return "\n".join([
        head("Drop-seq library chemistry"),
        '<div class="wrap" data-protocol-complete="true">',
        '<h1>Drop-seq &mdash; barcoded-bead RNA capture in nanoliter droplets</h1>',
        info('Defining source: <a href="https://doi.org/10.1016/j.cell.2015.05.002">'
             'Macosko et al., <i>Cell</i> (2015)</a>. The workflow follows the SeqA '
             'human–mouse comparison from the Supplemental Experimental Procedures.'),
        '<p class="research-notes"><a href="01_drop-seq-seq-well.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<h3>SeqA beads — human–mouse comparison</h3>',
        panel(duplex_rows(seqa.library, label="SeqA library"), cls="long",
              caption="Read1CustomSeqA enters after ACGT on the P5 side. Nextera Read 2 enters from the opposite end."),
        sp.read_content_table(seqa.library, seqa.primers, seqa.read_lengths, seqa.read_uses,
                              acquired_roles=seqa.acquired_roles, unassigned_roles=seqa.unassigned_roles),
        '<h3>Retina libraries — SeqA and SeqB</h3>',
        '<p>Retina replicates 1–3 used SeqA. Replicates 4–7 used SeqB. Both used the same '
        '20-base barcode-and-UMI read and a 60-base transcript read.</p>',
        panel(duplex_rows(seqb, label="SeqB library"), cls="long",
              caption="Read1CustomSeqB enters after AC on the SeqB bead-derived flank."),
        sp.read_content_table(seqb, D.seq_primers("SeqB"), {"Read 1": 20, "Read 2": 60},
                              {"Read 1": "extract", "Read 2": "include"},
                              acquired_roles=("Read 1", "Read 2"), unassigned_roles=D.UNASSIGNED_INDEX_ROLES),
        '<p>The supplement’s final bead note calls the SeqB primer a Read 2 primer. '
        'The primary sequencing procedure assigns it to Read 1, and its printed '
        'sequence lands immediately before the SeqB cell barcode. Index acquisition remains open.</p>',
        '<h2>From the barcoded bead to the retained 3′ library</h2>',
        caveat('INFERRED — the template-switch model uses three untemplated C bases to '
               'pair with the TSO. The study does not specify their number.'),
        '<p>The bead barcode and UMI enter the first cDNA during reverse transcription. '
        'Whole-transcriptome amplification copies the interval bounded by the two SMART '
        'sites, leaving the bead linker outside the amplicon. Tagmentation and PCR '
        'retain the bead end. The P5 hybrid pairs through AC on both bead batches, '
        'so the extra GT on SeqA comes from the template.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("captured_rna", "cells"),
            ("template_switched", "rt_ready_beads"),
            ("amplified_cdna", "exo_washed"),
            ("selected_tagmented", "tagment_input"),
            ("indexed_aliquot", "stopped_tagmentation"),
        )),
        '<details><summary>Sample settings and primer placement</summary>',
        info(seqa.limitation), sequencing_primers(graph), '</details>',
        '<details><summary>Published oligo names and source wording</summary>',
        discrepancies(), oligos(), '</details>',
        '</div>',
    ])


def main()->None:
    page = render()
    OUT.write_text(page,encoding="utf-8"); print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__=="__main__": main()
