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
c.report()
