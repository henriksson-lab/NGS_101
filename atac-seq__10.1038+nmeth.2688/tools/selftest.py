#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import atac_seq
from checks import Check
graph = atac_seq.protocol_graph()
check = Check()
for step_id, carried_from in (("indexed_pcr", "extend"), ("continue_pcr", "split_qpcr")):
    step = graph.steps[step_id]
    reagents = [port for port in step.inputs if port.role in
                (atac_seq.InputRole.STRUCTURAL, atac_seq.InputRole.CATALYST)]
    check(step_id + " uses primers and polymerase carried in the same tube",
          [graph.producer_of(port.material).id if graph.producer_of(port.material)
           else None for port in reagents], [carried_from] * 3)
check.report()
