#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import teloseq as M
from build_page import render
from checks import Check, run_common
from presentation_audit import Presentation, placeholder_outputs, sequencing_end_problems
from readout_order import early_output_views

c = Check()
c.section("Telo-seq source choices")
c("six telorettes", len(M.TELORETTES), 6)
c("shared core", [order.startswith(M.CORE) for order in M.TELORETTES], [True] * 6)
c("S1", M.S1, "ACTTCGTTCAGTTACGTATTGCTAGCAAT")
c("inferred AMII tip pairs to the S1 extension", M.AMII_TIP, "ATTGCT")

graph = M.protocol_graph()
motor_order = graph.materials["motor_adapter"].state.strands["molecule"].segs
c("The AMII stock diagram shows the inferred tip and leaves the physical 5′ end open",
  (motor_order[-1].top, motor_order[-1].inferred, motor_order[0].placeholder),
  (M.AMII_TIP, True, True))
for material_id in ("distal_tailed", "ampure_1x_eluate", "s1_annealed", "ampure_05x_eluate"):
    strand = graph.materials[material_id].state.strands["tagged C-rich strand"]
    c(f"{material_id} retains the distal C-rich 3′ end",
      tuple(part.top for part in strand.segs[-2:]), ("GAT", "A"))

for material_id in ("library", "recovered_library", "loaded_library"):
    strand = graph.materials[material_id].state.strands["motor-adapted chromosome"]
    c(f"{material_id} keeps the AMII contact and the distal dA on one strand",
      (strand.segs[0].top, strand.segs[1].top, *(part.top for part in strand.segs[-2:])),
      ("ACTTCGTTCAGTTACGT", "ATTGCT", "GAT", "A"))
    c(f"{material_id} keeps the unpublished AMII start, leader and motor in the 5′ label",
      ("AMII 5′ body" in graph.materials[material_id].state.strands, bool(strand.mod5)), (False, True))

c("The loaded molecule comes from the post-ligation bead eluate",
  (graph.steps["load_library"].inputs[0].material,
   graph.materials["recovered_library"].state is graph.materials["library"].state),
  ("recovered_library", True))

page = render()
presentation = Presentation()
presentation.feed(page)
presentation.close()
c("the open retained route ends at the loaded native library",
  [diagram["groups"][-1]["label"] for _, diagram in presentation.open_workflows()
   if diagram["sequencing_endpoint"] == "true"], ["Load the recovered library on GridION"])
c("the sequencing readout follows the loaded library", early_output_views(page), ())
c("open readout strand has known ends at the inferred AMII arm and the distal dA",
  sequencing_end_problems(page), [])
c("open production states each show sequence", placeholder_outputs(page), [])

run_common(c)
c.report()
