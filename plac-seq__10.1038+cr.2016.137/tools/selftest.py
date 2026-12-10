#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from checks import Check


if __name__ == "__main__":
    check = Check()
    graph = chem.SPEC.protocol_graph().require_publishable()
    strands = graph.materials["digested"].state.strands
    locus_a, locus_b = strands["locus A"], strands["locus B"]
    a_bottom, b_bottom = strands["locus A bottom"], strands["locus B bottom"]
    check("Locus A GATC overhang extends past its own top strand",
          (a_bottom.segs[0].top, a_bottom.end() - locus_a.end()), ("GATC", 4))
    check("Locus B GATC overhang precedes its own bottom strand",
          (locus_b.segs[0].top, b_bottom.col - locus_b.col), ("GATC", 4))
    plan, = graph.sequencing.values()
    copied = graph.materials["library_library"].state.strands["top"].segs
    check("Copied library retains the inferred dA/dT interfaces",
          tuple((part.top, part.inferred) for part in (copied[1], copied[-2])),
          (("T", True), ("A", True)))
    check("Sequencing plan and library drawing share the copied interfaces",
          (plan.library.segments[1], plan.library.segments[-2]), (copied[1], copied[-2]))
    check.report()
