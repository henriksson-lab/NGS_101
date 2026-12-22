#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

from checks import Check
from chemdraw import workflow_from_protocol_graph
from build_page import render
import ovation_rna_seq_v2 as model

c = Check()
graph = model.protocol_graph()
c("finished graph is publishable", graph.publishable, True)
c.raises("compact route cannot conceal a molecule-changing reaction",
         lambda: workflow_from_protocol_graph(
             graph, "library", omit_unchanged=frozenset({"library_pcr"})))
for material in ("spia_cdna", "spia_heat_finished", "recovered_spia_cdna", "primed_spia_cdna", "ds_spia_cdna",
                 "recovered_spia_duplex"):
    state = graph.materials[material].state
    c(f"{material} carries the illustrative poly(dT) window",
      any(seg.top == "TTTTTT" for strand in state.strands.values() for seg in strand.segs), True)
c("the variable sheared fragment makes no claim to a poly(dT) end",
  any(seg.top == "TTTTTT" for seg in graph.materials["fragmented_cdna"].state.strands["top"].segs),
  False)
c("the reference POST-SPIA extension uses its distinct E2 and E3 mixes",
  tuple(port.material for port in graph.steps["hexamer_second_strand"].inputs),
  ("primed_spia_cdna", "post_spia_e2_buffer", "post_spia_e3_enzyme"))
primed = graph.materials["primed_spia_cdna"].state
extended = graph.materials["ds_spia_cdna"].state
c("the post-SPIA daughter retains the primer as its 5′ start and extends toward the template 5′ side",
  (extended.strands["extended cDNA"].segs[0] is primed.strands["random primer"].segs[0],
   extended.strands["copy"].segs == primed.strands["copy"].segs,
   [part.top.upper() for part in extended.strands["extended cDNA"].segs]),
  (True, True, ["XXXXXX", "XXXXXXXXXXXX", "AAAAAA"]))
c("The selected shearing and size selection use the separate portions of the original cDNA sample",
  (graph.steps["fragment"].inputs[0].material, graph.steps["size_select"].inputs[0].material),
  ("shear_input", "selected_sheared_portion"))
c("The source sonication setting has percent duty cycle and total time",
  graph.materials["shear_condition"].label,
  "Covaris S1 sonication, 5% duty cycle, intensity 3, 200 cycles per burst and 180 s total")
c("end repair uses the recovered cDNA of the selected gel fraction",
  (graph.steps["recover_gel_cdna"].inputs[0].material, graph.steps["end_repair"].inputs[0].material),
  ("gel_cdna", "sized_cdna"))
reference = next(view.state for view in graph.annotations
                 if getattr(view, "title", "") == "Reference — historical unindexed adapter contact")
stem, terminal = reference.strands["reference adapter"].segs[-2:]
c("the unindexed reference aligns a 13-base stem beside the terminal dT",
  (len(stem.top), terminal.top), (13, "T"))
plan = graph.sequencing["library"]
c("the selected shearing branch assigns no individual read role", plan.acquired_roles,
  ("Sequencing output",))
c("the selected branch does not inherit comparison cycles", plan.read_lengths, {})
c("the sequenced library retains the PCR product",
  graph.materials["library"].state is graph.materials["amplified_library"].state, True)
page = render()
c("the open route shows the handoff of the selected library",
  page.index("The amplified sheared library goes to Illumina sequencing")
  < page.index('id="sequencing-readout"'), True)
c("the production route precedes the readout",
  page.index("How the library is built") < page.index('id="sequencing-readout"'), True)
c("both unresolved native ends surface in the readout",
  "unresolved native adapter ends" in page, True)
c.report()
