#!/usr/bin/env python3
from chem import protocol_graph
from checks import Check


check = Check()
graph = protocol_graph()
mixes = ("1", "2", "3", "4", "5", "6", "7", "8", "r1", "r2", "r3", "r4")
pool = graph.steps["pool_pcr1"]
transfers = [graph.producer_of(port.material) for port in pool.inputs]
reactions = [graph.producer_of(transfer.inputs[0].material) for transfer in transfers]
check("Each Table 3 mix contributes from a distinct PCR1 tube",
      sorted(reaction.id for reaction in reactions),
      sorted(f"pcr1_multiplex_{mix}" for mix in mixes))
check("Each PCR1 tube consumes a distinct cDNA aliquot",
      len({reaction.inputs[0].material for reaction in reactions}), len(mixes))
check.report()
