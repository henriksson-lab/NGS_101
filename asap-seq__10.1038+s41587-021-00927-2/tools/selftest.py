#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import asap_seq as M
from checks import Check
c = Check()
c("two separately sequenced modalities", len(M.FINAL_LIBRARIES), 2)
graph = M.protocol_graph()
copy = graph.materials["adt_first_copy"]
c("ADT indexing consumes the checked RPI-x-initiated strand",
  graph.steps["adt_pcr"].inputs[0].material, copy.id)
c("first copy retains the tag identifiers and installs the sample index",
  {part.feature for part in copy.chemical_state if part.feature},
  {M.CELL, M.UBI, M.ANTIBODY, M.ADT_I7})
c.report()
