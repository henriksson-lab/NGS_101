#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import long_read_chia_pet as M
from checks import Check
c=Check(); c.section("long-read ChIA-PET source transcription")
c("Bridge linker-F", M.BRIDGE_F, "CGCGATATCTTATCTGACT")
c("Bridge linker-R", M.BRIDGE_R, "GTCAGATAAGATATCGCGT")
c("Tn5 incubation", M.TAGMENTATION, (55, 5))
c("stated PCR-cycle ceiling", M.MAX_PCR_CYCLES, 13)
graph = M.protocol_graph()
allocation = graph.steps["allocate_pcr_beads"]
pool = graph.steps["pool_contact_pcr"]
precursors = tuple(
    graph.producer_of(graph.producer_of(tube.material).inputs[0].material).inputs[0].material
    for tube in pool.inputs
)
c("three pooled PCR products trace to three separate bead aliquots",
  (len(set(precursors)), precursors), (3, allocation.outputs))
c.report(exit_on_fail=True)
