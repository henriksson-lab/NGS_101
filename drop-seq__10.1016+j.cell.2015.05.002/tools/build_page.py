#!/usr/bin/env python3
"""Build the diagram-centric Drop-seq chemistry page."""
from __future__ import annotations
import sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE)); sys.path.insert(0,str(HERE.parents[1]/"lib"))
import drop_seq as D
import seqprimers as sp
from chemdraw import Segment,oligo,protocol_graph_panels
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


def construction()->str:
    return '<h2>Library construction</h2>\n'+protocol_graph_panels(D.protocol_graph(),cls="long")


def sequencing()->str:
    lib=D.final_library()
    alt=D.final_library(variant="SeqA")
    roles = ("Read 1", "Read 2")
    unassigned = D.UNASSIGNED_INDEX_ROLES
    return f'''{sp.section(lib, D.seq_primers(), heading="SeqB libraries (retina replicates 4–7)",
            intro="NextSeq 500 with Read1CustomSeqB. The retina experiment acquired 20-base Read 1 and 60-base Read 2. "
                  "Its index acquisition remains unassigned.",
            required_roles=roles, unassigned_roles=unassigned,
            read_lengths={**D.READ_LENGTHS, "Read 2": 60})}
{sp.section(alt, D.seq_primers("SeqA"), heading="SeqA library (human–mouse experiment)",
            intro="NextSeq 500 with Read1CustomSeqA and 20/50-base paired reads. The library carries N701 on P7 "
                  "and the common P5 hybrid. The later inventor-lab guide specifies an 8-base i7 read when "
                  "multiplexing; index acquisition for this experiment remains unassigned.",
            required_roles=roles, unassigned_roles=unassigned, read_lengths=D.READ_LENGTHS)}
'''


def main()->None:
    page="\n".join([head("Drop-seq library chemistry"),'<div class="wrap" data-protocol-complete="true">','<h1>Drop-seq &mdash; barcoded-bead RNA capture in nanoliter droplets</h1>',info('Defining source: <a href="https://doi.org/10.1016/j.cell.2015.05.002">Macosko et al., <i>Cell</i> (2015)</a>.'),info('Oligos and conditions: the paper\u2019s Supplemental Information (Table S6 and Supplemental Experimental Procedures). Two bead batches were used. The construction workflow follows the human–mouse comparison with Barcoded Bead SeqA.'),caveat('<b>Inferred bases.</b> Only the untemplated CCC added by the reverse transcriptase (paired by the TSO rGrGrG) is inferred from the standard template-switching mechanism; its length is not printed. Steps carrying it are marked INFERRED.'),oligos(),discrepancies(),construction(),sequencing(),'</div>'])
    OUT.write_text(page,encoding="utf-8"); print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__=="__main__": main()
