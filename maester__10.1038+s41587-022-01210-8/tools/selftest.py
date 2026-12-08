#!/usr/bin/env python3
from chem import protocol_graph
from protocol_graph import InputRole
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
pcr2_input = graph.materials["pcr2_input"].state
library = graph.materials["library"].state
co1_product = graph.materials["pcr1_4"].state
check("Figure 3 primer copy follows mix 4 into PCR2 and the library",
      (pcr2_input is co1_product,
       graph.steps["pcr2_index"].inputs[0].role,
       [segment.top for segment in pcr2_input if segment.name == "MT-CO1_6547 primer copy"],
       [segment.top for segment in library if segment.name == "MT-CO1_6547 primer copy"]),
      (True, InputRole.TEMPLATE, ["GGTCGAAGAAGGTGGTGTTGA"], ["GGTCGAAGAAGGTGGTGTTGA"]))
plan = graph.sequencing["library"]
check("The sequenced mitochondrial mate remains recorded without a primer assignment",
      [(read.read, read.cycles) for read in plan.unplaced_reads], [("Read 2", "256")])
check.report()
