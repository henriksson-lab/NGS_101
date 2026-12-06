#!/usr/bin/env python3
"""Exercise the complete source-owned graph; no independent oligo transcription claimed."""
import sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import scmnase_seq as S
from checks import Check
graph = S.protocol_graph()
geometry = graph.steps["adapter_ligation"].geometry
fragment, stock = geometry.scenes
adapter = next(view.state for view in graph.annotations if view.target == "adapter_ligation")
c = Check()
c("Source stock stays distinct from the donor reference",
  (geometry.availability, graph.materials["adapters"].state is stock, stock.ligation_ends),
  ("unavailable", True, ()))
c("Source-type ligation uses one inferred 3′ dT donor end",
  [(end.polarity, adapter.strands[end.strand].segs[-1].top,
    adapter.strands[end.strand].segs[-1].inferred) for end in adapter.ligation_ends],
  [("3-prime", "T", True)])
c("Both substrate ends are explicitly shown",
  [(end.owner, end.polarity) for end in fragment.ligation_ends],
  [("substrate", "3-prime"), ("substrate", "3-prime")])
c.report()
