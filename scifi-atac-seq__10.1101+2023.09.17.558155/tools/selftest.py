#!/usr/bin/env python3
"""Import-time validation for the scifi-ATAC-seq construction model."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from scifi_atac import protocol_graph
from checks import Check

check = Check()
graph = protocol_graph()
check("Analytical qPCR uses the cleaned 1 µl aliquot", graph.steps["qpcr"].inputs[0].material, "qpcr_aliquot")
check("Production PCR uses retained DNA and the analytical cycle decision",
      (graph.steps["library_pcr"].inputs[0].material, graph.steps["library_pcr"].inputs[-1].material),
      ("retained_dna", "production_cycles"))
check("GEM linear copying consumes the preparation after the opening hold",
      graph.steps["droplet_extension"].inputs[0].material, "gem_opening_product")
check("Recovered GEM copies retain the single-strand state through index PCR input",
      list(graph.materials["retained_dna"].state.strands), ["bead-primed copy"])
check.report()
