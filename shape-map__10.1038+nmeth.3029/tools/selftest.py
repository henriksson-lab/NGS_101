#!/usr/bin/env python3
"""Check that the 16S reference and both TruSeq ends reach the readout."""
import build_page
from checks import Check
from chemdraw import revcomp
from presentation_audit import placeholder_outputs, sequencing_end_problems

S = build_page.M
c = Check()
graph = S.protocol_graph()
product = graph.materials["adapted"].state
plan = graph.sequencing["library"]
c("ordered universal strand", "".join(part.top for part in S.UNIVERSAL),
  "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT")
c("ordered indexed strand", "".join(part.top for part in S.INDEXED),
  "GATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACGATCTCGTATGCCGTCTTCTGCTTG")
c("both forks preserve the assigned ends", [seg.top for seg in product.strands["top"].segs],
  [seg.top for seg in plan.library])
c("the opposed 16S DNA window is a reverse complement of the selected reference",
  S.DNA_WINDOW.top, revcomp(S.RIBOSOMAL_WINDOW.replace("U", "T")))
c("candidate i7 site precedes the vendor example member",
  S.sp.locate(plan.library, S.sp.TRUSEQ["I1"]).reads[:6], "ATCACG")
c("candidate Read 1 and Read 2 enter opposing cDNA flanks",
  [S.sp.locate(plan.library, S.sp.TRUSEQ[role]).reads_from for role in ("R1", "R2")],
  ["Unknown 5′ cDNA flank", "Unknown 3′ cDNA flank"])
markup = build_page.render()
c("both final ends are supported by the open production route", sequencing_end_problems(markup), [])
c("each visible production output carries sequence", placeholder_outputs(markup), [])
c.report()
