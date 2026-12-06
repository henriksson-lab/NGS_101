#!/usr/bin/env python3
"""Import-time validation for the Microwell-seq construction model."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import microwell_seq
from checks import Check

check = Check()
graph = microwell_seq.protocol_graph()
pool = graph.steps["pool_wta"]
aliquots = tuple(
    graph.producer_of(graph.producer_of(port.material).inputs[0].material).inputs[0].material
    for port in pool.inputs
)
check("four pooled WTA products trace to the four washed-bead aliquots",
      (len(set(aliquots)), aliquots), (4, graph.steps["allocate_wta"].outputs))
check.report(exit_on_fail=True)
