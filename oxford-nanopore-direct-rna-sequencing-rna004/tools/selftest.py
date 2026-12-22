#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import direct_rna
from checks import Check,run_common
c = Check()
run_common(c)
graph = direct_rna.protocol_graph()
stabilized = graph.materials["hybrid"].state
loaded = graph.materials["loaded_library"].state
c("RTA oligo(dT) window pairs at the native RNA end",
  tuple(part.top for part in graph.materials["adapted"].state.strands["primer strand"].segs[-1:]),
  ("TTTTT",))
c("RT extends the RTA window with further DNA thymidines",
  tuple(part.top for part in stabilized.strands["primer strand"].segs[2:4]),
  ("TTTTT", "TTTTT"))
c("The hybrid survives heating and cooling before bead recovery",
  (graph.materials["cooled_hybrid"].state is stabilized,
   graph.steps["rt_cleanup"].inputs[0].material),
  (True, "cooled_hybrid"))
c("RLA ligation takes the cleared RT eluate from the washed RNA–cDNA beads",
  (graph.steps["rt_cleanup"].inputs[-1].material,
   graph.steps["recover_rt_eluate"].inputs[0].material,
   graph.steps["ligate_rla"].inputs[0].material),
  ("rt_ethanol_wash", "rt_pellet", "rt_clean"))
c("The loaded motor adapter follows the RNA-linked RTA arm and its overhang",
  loaded.strands["molecule"].segs[-3:],
  [direct_rna.RTA_JOINED, direct_rna.RTA_OVERHANG, direct_rna.RLA_LIBRARY_END])
c("The RTA strands are the printed custom-RTA orders",
  (direct_rna.RTA_JOINED.top + direct_rna.RTA_OVERHANG.top,
   direct_rna.RTA_TETHER_TAIL.top + direct_rna.RTA_PRIMER_ARM.top + "T" * 10),
  ("GGCTTCTTCTTGCTCTTAGGTAGTAGGTTC", "GAGGCGAGCGGTCAATTTTCCTAAGAGCAAGAAGAAGCCTTTTTTTTTT"))
c("Loaded library preserves the state produced by RLA ligation",
  loaded is graph.materials["ligated"].state, True)
c("The RNA library and the two priming-port additions meet only at SpotON loading",
  ([port.material for port in graph.steps["second_prime_rna_flowcell"].inputs],
   [port.material for port in graph.steps["load_flowcell"].inputs]),
  (["rna_flowcell_first_primed", "second_rna_flush"], ["loading_mix", "primed_flowcell"]))
plan = graph.sequencing["loaded_library"]
c("Pore-entry order reaches poly(A) before native transcript",
  [part.name for part in plan.library][-3:],
  [direct_rna.POLY_A_CONTACT.name, direct_rna.POLY_A_EXTENSION.name, direct_rna.RNA_BODY.name])
c.report()
