#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem
from checks import Check
check = Check()
graph = chem.protocol_graph()
for key in ("ispcr_copy_tso", "ispcr_copy_rt", "preamp"):
    primer_ports = [port.material for port in graph.steps[key].inputs
                    if port.role is chem.InputRole.STRUCTURAL]
    check(key + " uses the same physical ISPCR primer", primer_ports, ["ispcr"])
check("preamplification uses the derived duplex",
      graph.steps["preamp"].geometry.template is graph.materials["ispcr_duplex"].state, True)
check.report()
