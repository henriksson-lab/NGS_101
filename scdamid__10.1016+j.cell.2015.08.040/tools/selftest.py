#!/usr/bin/env python3
"""Import-time validation for the scDamID construction model."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import scdamid
from checks import Check

check = Check()
graph = scdamid.protocol_graph()
for step_id in ("preamp_pcr", "library_pcr"):
    step = graph.steps[step_id]
    substrate = graph.materials[step.inputs[0].material]
    check(f"{step_id} geometry refers to its incoming material",
          step.geometry.template is substrate.state, True)
check.report()

