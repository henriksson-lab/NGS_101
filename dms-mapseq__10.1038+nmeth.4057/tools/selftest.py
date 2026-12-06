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
circle = M.protocol_graph().materials["circle"].state
c("cDNA circle closes copied RNA to RT handle",
  (circle.closure_left, circle.closure_right),
  ("mutation-bearing cDNA","RT-primer handle"))
c.report()
