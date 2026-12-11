#!/usr/bin/env python3
"""Source-transcription checks for UDA-seq (Supplementary Table 7, primer summary)."""
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem as P
from build_page import render
from checks import Check, Source, have
from presentation_audit import measure
from storage import sources_root

def joined(parts):
    return "-".join("[8-bp sample index]" if s.placeholder else s.top for s in parts)

c=Check()
c.section("UDA-seq Supplementary Table 7 transcription")
c("Truseq-i5 index primer template", joined(P.truseq_i5_index_primer()),
  "AATGATACGGCGACCACCGAGATCT-[8-bp sample index]-ACACTCTTTCCCTACACGACGCTCTTCCGATCT")
c("Nextare-i7 index primer template", joined(P.nextera_i7_index_primer()),
  "CAAGCAGAAGACGGCATACGAGAT-[8-bp sample index]-GTCTCGTGGGCTCGG")
c("P5 primer", P.P5_PRIMER, "AATGATACGGCGACCACCGAGA")
c("Partial TSO", P.PARTIAL_TSO, "AAGCAGTGGTATCAACGCAGAG")
c("Tn5-top_ME bases", "".join(s.top for s in P.tn5_top()), "CTGTCTCTTATACACATCT")
c("Tn5-bottom_Read2N", "".join(s.top for s in P.tn5_bottom()), "GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG")
guide = Source(
    sources_root() / "10x-chromium-single-cell-multiome-atac-gene-expression"
    / "CG000338_ChromiumNextGEM_Multiome_ATAC_GEX_User_Guide_RevB.pdf.txt",
    "10x CG000338 Rev B Appendix, p. 80",
)
if have(c, guide):
    text = guide.path.read_text()
    order = "-".join("N16" if seg.placeholder else seg.top for seg in P.atac_bead_parts())
    c("Source ATAC bead ordering", order in text, True)
    source_layout = order + "-" + P.nx.S5 + P.nx.ME
    c("Source ATAC final library places spacer before S5", source_layout in text, True)
    c("UDA ATAC retains the vendor bead prefix before S5",
      P.ATAC.top().startswith(order.replace("-", "").replace("N16", "N" * 16) + P.nx.S5), True)
graph = P.protocol_graph()
transferred = graph.materials["tagmented_cdna"].state.strands["transferred"]
c("The retained RNA tagmentation view carries the published s7–ME strand",
  list(transferred.segs[:2]), P.tn5_bottom())
contact = P.rna_i7_copy_contact()
c("The library primer's contact occupies the copied s7 interval",
  contact.site(), (len(P.nx.ME), len(P.nx.ME) + len(P.nx.S7)))
page = measure(render())
c("One connected primary workflow supports the visible sequence gate",
  (page["visible_workflows"], page["split_graph_flows"]),
  (1, []))
c("The primary reaction diagram passes the sequence gate", page["visible_sequence_gate"], True)
c.report()
