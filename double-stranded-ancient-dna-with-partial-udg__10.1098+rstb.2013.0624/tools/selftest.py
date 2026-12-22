#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import partial_udg as M
from checks import Check
c = Check()
c.section("source transcription")
c("representative P5/P7 barcode pair", (M.P5_BARCODE, M.P7_BARCODE), ("ATCGATT", "GACTTAT"))

g = M.protocol_graph()
for step_id, material_id in (("prehyb_pcr", "fill_inactivated"), ("index_pcr", "index_template")):
    step = g.steps[step_id]
    c(step_id+" geometry references the actual short-adapter input",
      step.inputs[0].material == material_id and
      step.geometry.template in (g.materials[material_id].state,
                                 g.materials[material_id].chemical_state), True)
c.report()
