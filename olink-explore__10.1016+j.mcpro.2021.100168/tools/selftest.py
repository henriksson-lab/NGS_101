#!/usr/bin/env python3
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
from checks import Check
import olink_explore as model
c = Check()
graph = model.protocol_graph()
c("finished graph is publishable", graph.publishable, True)
for step_id, input_id in (("pcr1", "reporter"), ("pcr2", "pooled_preamp")):
    c(f"{step_id} uses the incoming reporter state",
      graph.steps[step_id].geometry.template is graph.materials[input_id].state, True)
c("The two matched probes enter hybridization as separate physical inputs",
  [port.material for port in graph.steps["hybridize_probes"].inputs],
  ["bound_forward", "bound_reverse"])
c("PCR1 receives both primers, enzyme and mixture components carried from the extension mixture",
  [graph.producer_of(port.material).id for port in graph.steps["pcr1"].inputs[2:]],
  ["extend"] * 4)
c("The representative assay and sample-index regions survive physical panel pooling",
  graph.materials["purified_library"].state is graph.materials["library"].state, True)
c.report()
