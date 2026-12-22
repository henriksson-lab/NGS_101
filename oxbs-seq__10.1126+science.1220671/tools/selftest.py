#!/usr/bin/env python3
"""Check the original MspI borders and the matched sequencing products."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import oxrrbs_2012 as model
from checks import Check
from chemdraw import revcomp

checks = Check()
graph = model.protocol_graph()
cut = graph.materials["cut"].state
checks("MspI produces two 5′ CG overhangs",
       tuple((record.polarity, cut.strands[record.strand].segs[0].top)
             for record in cut.overhangs), (("5-prime", "CG"), ("5-prime", "CG")))
checks("Klenow fills both MspI ends in the selected orientation",
       (model.LEFT, model.RIGHT), ("CGG", "CCG"))
for prefix in ("oxrrbs", "rrbs"):
    treated = graph.materials[prefix + "_sulfonated"].state
    checks(prefix + " preserves the sulfonated intermediate until membrane desulfonation",
           ("sulfonated deoxyuridine" in treated.strands["retained strand"].segs[3].note,
            graph.steps[prefix + "_desulfonate"].inputs[0].material),
           (True, prefix + "_column_bound"))
    state = graph.materials[prefix + "_converted"].state
    top = state.strands["retained strand"].segs
    checks(prefix + " displays desulfonated U before PCR",
           (top[3].top, top[5].top, top[3].note, graph.steps[prefix + "_pcr"].inputs[0].material),
           ("UGG", "UUG", "U denotes deoxyuridine after column desulfonation.", prefix + "_converted"))
    state = graph.materials[prefix + "_stock"].state
    top = state.segments
    checks(prefix + " retains both copied MspI boundaries after PCR and recovery",
           (top[3].top, top[5].top), ("TGG", "TTG"))
    checks(prefix + " retains supported PCR-derived ends and inward Read 1 arm",
           (top[0].top, top[1].top + top[2].top, top[-2].placeholder, top[-1].top),
           (model.SHARED_FORWARD_CAP, model.TRUSEQ_READ1, True,
            revcomp(model.SHARED_REVERSE_CAP)))
checks("Both endpoints have a reported Read 1 alone",
       tuple(plan.acquired_roles for plan in graph.sequencing.values()),
       (("Read 1",), ("Read 1",)))
checks.report()
