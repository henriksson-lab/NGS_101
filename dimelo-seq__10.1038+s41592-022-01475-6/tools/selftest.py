#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import dimelo_seq
from checks import Check
from protocol_graph import InputRole

check = Check()
graph = dimelo_seq.protocol_graph()
ligation = graph.steps["attach_motor_adapter"]
template, = (port.material for port in ligation.inputs if port.role is InputRole.TEMPLATE)
check("conditioning receives the retained end-prepared DNA",
      graph.steps["condition_end_prep"].inputs[0].material, "end_prepared_clean")
check("ligation aliquot comes from the conditioned end-prepared DNA",
      graph.steps["allocate_ligation_dna"].inputs[0].material, "ligation_ready")
check("motor adapter ligation uses the selected DNA aliquot", template,
      "ligation_dna_aliquot")
prepared_duplex = graph.materials[template].state
check("pelleting keeps the end-prepared duplex in the retained fraction",
      prepared_duplex is graph.materials["end_prepared"].state)
check("both strands keep a 5′ phosphate and 3′ dA at ligation",
      [(strand.mod5, strand.segs[-1].top) for strand in prepared_duplex.strands.values()],
      [("p", "A"), ("p", "A")])
check.report()
