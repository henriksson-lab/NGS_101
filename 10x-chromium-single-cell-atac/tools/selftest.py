#!/usr/bin/env python3
"""Import-time validation for the 10x Chromium scATAC model."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from chromium_atac import protocol_graph
from checks import Check

check = Check()
graph = protocol_graph()
check("First sample-index copy uses DNA recovered through SPRIselect",
      graph.steps["index_copy"].inputs[0].material, "spri_cleanup_retained")
check("Continued PCR uses the copied complement of the bead P5 arm",
      (graph.steps["index_pcr"].inputs[0].material, graph.steps["index_pcr"].geometry.reverse.name),
      ("index_first_copy", "SI-PCR Primer B"))
check.report()
