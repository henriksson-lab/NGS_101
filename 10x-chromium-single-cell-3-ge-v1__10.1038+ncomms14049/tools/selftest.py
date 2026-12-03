#!/usr/bin/env python3
"""Import-time validation for the 10x 3' Gene Expression v1 model."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import chromium_v1
from checks import Check

check = Check()
graph = chromium_v1.protocol_graph()
check("Switch handle appears only after template switching",
      [state.strands["cDNA"].segs[-1].name for state in
       (graph.materials["first_strand"].state, graph.materials["recovered"].state)],
      ["antisense cDNA", "template-switch end"])
check.report()
