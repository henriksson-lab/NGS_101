#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import methylc_seq
from checks import Check
checks = Check()
graph = methylc_seq.protocol_graph()
geometry = graph.steps["adapter_ligation"].geometry
adapter, insert = geometry.scenes
checks("Adapter and insert use the inferred cohesive geometry", geometry.kind, "cohesive")
checks("The inferred donor end is a single 3′ dT",
       [(end.polarity, adapter.strands[end.strand].segs[-1].top,
         adapter.strands[end.strand].segs[-1].inferred) for end in adapter.ligation_ends],
       [("3-prime", "T", True)])
top = insert.strands["top"]
bottom = insert.strands["bottom"]
checks("The two 3′ dA tails occupy unpaired opposite ends",
       (set(top.cells()) - set(bottom.cells()), set(bottom.cells()) - set(top.cells())),
       ({top.span("3′ dA")[0]}, {bottom.span("3′ dA")[0]}))
checks.report()
