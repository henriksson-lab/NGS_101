#!/usr/bin/env python3
from __future__ import annotations
import sys
from pathlib import Path
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import plate_scatac as P
from checks import Check
c=Check(); c.section("2018 Supplementary Methods transcription")
c("N701",P.N701,"CAAGCAGAAGACGGCATACGAGATTCGCCTTAGTCTCGTGGGCTCGG")
c("S502",P.S502,"AATGATACGGCGACCACCGAGATCTACACCTCTCTATTCGTCGGCAGCGTC")
graph = P.protocol_graph()
production_inputs = {
    port.material: port.role
    for port in graph.steps["indexed_pcr"].inputs
}
c("Optimization contributes only the selected cycle setting to production",
  (production_inputs.get("chosen_production_cycles"),
   "optimization_qpcr_result" in production_inputs),
  (P.InputRole.CONDITION, False))
c("Sequencing follows the retained pool after analytical allocation",
  "sequencing_stock" in graph.sequencing, True)
c.report()
