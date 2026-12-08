#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import m3_seq as M
from checks import Check

c = Check()
c("plate and droplet cell-barcode parts",
  sum(s.feature is not None and s.feature.role == "cell_barcode" for s in M.FINAL_LIBRARY), 2)
graph = M.protocol_graph()
c("the final i7 primer contact uses the retained pre-index cDNA state",
  graph.steps["library_pcr"].geometry.template is graph.materials["spri_after_final_rt_kept"].state,
  True)
c.report()
