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
hybrid = graph.materials["cdna"].state
c("reverse transcription retains the original linked template",
  hybrid.strands["template"].segs,
  graph.materials["rrna_depleted"].state.strands["strand"].segs)
c("the blocked ddC is outside the primer contact",
  hybrid.strands["template"].unpaired, ("blocked terminal dideoxy-C",))
c("hydrolysis preserves just the cDNA and its spacer",
  {name: strand.segs for name, strand in
   graph.materials["clean_cdna"].state.strands.items()},
  {"strand": hybrid.strands["strand"].segs})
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
