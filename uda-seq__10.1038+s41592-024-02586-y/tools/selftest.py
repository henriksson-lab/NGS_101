#!/usr/bin/env python3
"""Source-transcription checks for UDA-seq (Supplementary Table 7, primer summary)."""
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem as P
from build_page import render
from checks import Check, Source, have
from presentation_audit import measure
from protocol_graph import InputRole
from seqprimers import SeqPrimer, locate_all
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
    c("Source ATAC library prints the opposite mosaic end and S7 interval",
      "--" + P.nx.ME_RC + P.nx.S7_RC + "-N8-" in text, True)
    c("UDA ATAC retains the vendor bead prefix before S5",
      P.ATAC.top().startswith(order.replace("-", "").replace("N16", "N" * 16) + P.nx.S5), True)
graph = P.protocol_graph()
gem_atac = graph.materials["gem_atac"].state
barcoded_atac = graph.materials["gem_barcoded_atac"].state
c("Barcode ligation preserves the inferred opposite S7–ME transferred strand",
  [(seg.top, seg.inferred) for seg in barcoded_atac.strands["opposite"].segs[:2]],
  [(P.nx.S7, True), (P.nx.ME, True)])
c("The representative opposite strand is carried unchanged into the barcoded duplex",
  barcoded_atac.strands["opposite"].segs, gem_atac.strands["opposite"].segs)
candidate = graph.materials["enrichment_partial_p5"]
c("Partial P5 is an explicitly inferred Table 7 candidate",
  (candidate.inferred, candidate.state[0].inferred, candidate.state[0].top),
  (True, True, P.P5_PRIMER))
c("All four downstream PCRs use the separate Partial P5 supply",
  {step.id for step in graph.steps.values()
   if any(port.material == candidate.id and port.role == InputRole.STRUCTURAL
          for port in step.inputs)},
  {"atac_pcr", "cdna_bio_pcr", "cdna_pcr", "rna_pcr"})
primer = SeqPrimer("P5", "Partial P5 candidate", candidate.state[0].top)
for library in (P.ATAC, P.RNA):
    hits = locate_all(library, primer, min_anneal=len(primer.seq))
    c(f"{library.name} has one full-length P5-side contact for the candidate",
      [(hit.strand, hit.start, hit.end, hit.free5) for hit in hits],
      [("bottom", 0, len(primer.seq), 0)])
transferred = graph.materials["tagmented_cdna"].state.strands["transferred"]
c("The retained RNA tagmentation view carries the published s7–ME strand",
  list(transferred.segs[:2]), P.tn5_bottom())
contact = P.rna_i7_copy_contact()
c("The library primer's contact occupies the copied s7 interval",
  contact.site(), (len(P.nx.ME), len(P.nx.ME) + len(P.nx.S7)))
page = measure(render())
c("The RNA route and the two ATAC views carry visible production sequence",
  (page["visible_workflows"], page["split_graph_flows"], page["visible_placeholder_outputs"]),
  (3, [], []))
c("The final PCRs install the library sequences before size selection",
  [graph.materials[amplified].state is graph.materials[library].state
   for amplified, library in (("rna_amplified", "rna_library"), ("atac_amplified", "atac_library"))],
  [True, True])
c("The primary reaction diagram passes the sequence gate", page["visible_sequence_gate"], True)
c.report()
