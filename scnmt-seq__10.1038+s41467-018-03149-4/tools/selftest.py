#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import scnmt_seq
from chemdraw import protocol_graph_panels, revcomp
import illumina as il
from checks import Check
graph = scnmt_seq.protocol_graph()
check = Check()
check("DNA PCR premix has a rendered preparation path",
      "Combine ReadyMix with PE1.0 and iTAG primers" in protocol_graph_panels(graph), True)
for branch, terminal in (("RNA", "rna_library"), ("DNA", "dna_sequencing_pool")):
    plan = graph.sequencing[terminal]
    check(branch + " library has P5 and P7 ends",
          (plan.library.top().startswith(il.P5), plan.library.top().endswith(revcomp(il.P7))),
          (True, True))
    check(branch + " library reports two opposing EL16 reads", plan.acquired_roles, ("Read 1", "Read 2"))
check("Nextera XT library is recovered from post-gap-fill indexing PCR",
      graph.steps["rna_index_pcr"].inputs[0].material, "rna_gap_filled")
check.report()
