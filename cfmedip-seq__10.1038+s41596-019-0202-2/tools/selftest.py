#!/usr/bin/env python3
"""Regression for the native single-strand IP PCR boundary."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import chem
from checks import Check
c=Check()
g=chem.protocol_graph()
# Both reactions start from separate aliquots of the same single-stranded IP mixture.
pcr_steps = (g.steps["library_pcr"], g.steps["library_pcr_second"])
c("Production PCR has two distinct tube inputs",
  tuple(step.inputs[0].material for step in pcr_steps), ("pcr_tube_1", "pcr_tube_2"))
c("Both PCR geometries retain their incoming IP mixture",
  all(step.geometry.template is g.materials[step.inputs[0].material].state for step in pcr_steps),
  True)
c("Cleanup receives the physical pool of both PCR products",
  (tuple(port.material for port in g.steps["pool_pcr"].inputs),
   g.steps["ampure_cleanup"].inputs[0].material),
  (tuple(step.outputs[0] for step in pcr_steps), g.steps["pool_pcr"].outputs[0]))
c.report()
