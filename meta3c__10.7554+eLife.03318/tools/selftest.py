#!/usr/bin/env python3
"""Check the retained custom adapter intervals and their candidate primer contacts."""
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
from checks import Check
from seqprimers import locate
import chem

graph = chem.protocol_graph()
plan = graph.sequencing["sequencing_library"]
check = Check()
for primer, expected in zip(plan.primers, (("bottom", ("MM77 PE site",), 0, 33),
                                          ("top", ("MM76 PE site", "PE PCR Primer 2.0 tail and P7 (rc)"), 0, 37)),
                           strict=True):
    hit = locate(plan.library, primer)
    check(f"{primer.role} candidate pairs over the printed PE interval",
          (hit.strand, hit.covers, hit.free5, hit.end - hit.start) if hit else None, expected)
adapted = "".join(part.top for part in chem.adapted_strand())
check("Both printed adapter intervals survive selection, PCR and final cleanup",
      [adapted in graph.materials[name].state.top()
       for name in ("adapter_ligated", "selected_fragments", "amplified_library", "sequencing_library")],
      [True] * 4)
published = graph.materials["sequencing_library"].state.top()
check("Library ends are the inferred PE PCR Primer 1.0 and 2.0 ends",
      (published.startswith(chem.PE_PCR_PRIMER_1), published.endswith(chem.revcomp(chem.PE_PCR_PRIMER_2))),
      (True, True))
check.report()
