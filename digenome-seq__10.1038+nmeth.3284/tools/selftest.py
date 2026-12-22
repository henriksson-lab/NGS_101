#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
from checks import Check
import chem

c = Check()
graph = chem.protocol_graph()
plan = graph.sequencing["submitted_library"]
c("The sequenced material retains the ligation product",
  graph.materials["submitted_library"].state is graph.materials["library"].state, True)
c("The validation amplicon archive supplies no read roles or cycles to the WGS plan",
  (plan.acquisition_unspecified, plan.acquired_roles, plan.read_lengths, plan.deposited_reads),
  (True, (), {}, ()))
c("The 2016 companion's no-PCR statement leaves the ligation product as the sequenced molecule",
  any(step.kind.name == "PCR" for step in graph.steps.values()), False)
c.report()
