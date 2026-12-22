#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import slam_seq as S
from checks import Check
import illumina as il
import seqprimers as sp
from chemdraw import revcomp
c=Check(); c.section("source transcription")
c("standard alkylation conditions", S.ALKYLATION, {"IAA_mM":10,"DMSO_percent":50,"phosphate_mM":50,"pH":8,"temperature_C":50,"minutes":15})
graph = S.protocol_graph()
plan = graph.sequencing["library"]
c("Lexogen FWD P5 and P7 ends remain through magnetic bead cleanup",
  (plan.library.top().startswith(il.P5), plan.library.top().endswith(revcomp(il.P7))),
  (True, True))
c("final product is the same amplicon that reached bead purification",
  plan.library is graph.materials["amplified_library"].chemical_state, True)
read1, = tuple(primer for primer in plan.primers if primer.role == "Read 1")
c("Read 1 enters the RNA-sense insert from the second-strand arm",
  sp.locate(plan.library, read1).strand, "bottom")
c("QuantSeq FWD guide reference holds a six-base sample index",
  [part.top for part in plan.library if part.feature and part.feature.role == "sample_index"],
  ["NNNNNN"])
c.report()
