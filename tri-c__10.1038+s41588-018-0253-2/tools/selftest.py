#!/usr/bin/env python3
"""Check the local Tri-C library ligation boundaries."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

from checks import Check
from chem import protocol_graph

checks = Check()
graph = protocol_graph()
adapter, substrate = graph.steps["adapter_ligation"].geometry.scenes
end = adapter.ligation_ends[0]
tail = adapter.strands[end.strand].segs[-1]
checks("The inferred donor end is a single 3′ dT", (end.polarity, tail.top, tail.inferred),
       ("3-prime", "T", True))
checks("The ligation scene preserves both 3′ dA substrate ends",
       [(e.owner, e.polarity) for e in substrate.ligation_ends],
       [("substrate", "3-prime"), ("substrate", "3-prime")])
checks("USER consumes the actual adapter-ligated DNA",
       graph.steps["user_treatment"].inputs[0].material, "adapter_ligated_dna")
checks.report()
