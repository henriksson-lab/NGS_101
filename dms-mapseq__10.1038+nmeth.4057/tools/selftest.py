#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import dms_mapseq as M
from checks import Check
c=Check()
c("published linker-2",M.LINKER,"CACTCGGGCACCAAGGA")
c("published complete RT-primer bases around iSp18", M.RT_PRIMER,
  "GATCGTCGGACTGTAGAACTCTGAACCTGTCGCAAGCAGAAGACGGCATACGAGATTCCTTGGTGCCCGAGTG")
c("published oNTI231", M.PCR_FORWARD, "CAAGCAGAAGACGGCATACGA")
c("published oNTI202", M.READ1, "CGACAGGTTCAGAGTTCTACAGTCCGACGATC")
graph = M.protocol_graph()
plan = graph.sequencing["library"]
c("source read length belongs only to Read 1", plan.read_lengths, {"Read 1": 50})
c("physical index width does not assign acquisition", plan.unassigned_roles, ("Index 1 (i7)",))
c("PCR-derived sample index is six bases",
  next(len(segment) for segment in plan.library if segment.name == "sample index"), 6)
circle = graph.materials["circle"].state
c("cDNA circle closes copied RNA to RT handle",
  (circle.closure_left, circle.closure_right),
  ("mutation-bearing cDNA","RT-primer handle"))
c.report()
