#!/usr/bin/env python3
"""Validate the scTHS-seq construction model and native IVT handoff."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import scths
from checks import Check

check = Check()
graph = scths.protocol_graph()
ivt = graph.materials["ivt_rna"].state
released = ivt.strands["released RNA"]
coding = ivt.strands["coding DNA"]
check("Table S12 connector starts the released RNA in its copied DNA interval",
      (released.segs[0].top, released.col - coding.col, released.partner),
      ("GGGAGAUCCACGCGC", len(coding.segs[0].top), None))
check.report()
