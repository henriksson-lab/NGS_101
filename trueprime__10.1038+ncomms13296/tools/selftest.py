#!/usr/bin/env python3
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
from chem import (TRUEPRIME_AMPLIFICATION_C,
                  TRUEPRIME_INACTIVATION_C,
                  TRUEPRIME_PRIMER_LENGTH_NT, ION_A_BODY, ION_P1_BODY, protocol_graph, purified_qc_graph, workflow)
from checks import Check
from chemdraw import revcomp

c = Check()
# Picher et al., main text/Fig. 3 and Whole genome amplification Methods.
c("principal TthPrimPol primer range", TRUEPRIME_PRIMER_LENGTH_NT, (7, 9))
c("WGA and phi29 inactivation temperatures",
  (TRUEPRIME_AMPLIFICATION_C, TRUEPRIME_INACTIVATION_C), (30, 65))
workflow()
qc = purified_qc_graph()
c("Strand displacement retains the modeled primer in the separate yield assay",
  qc.materials["primed"].state.strands["daughter"].segs[0] is
  qc.materials["amplified"].state.strands["daughter"].segs[0], True)
graph = protocol_graph()
lib = graph.materials["sequencing_library"].state.strands["top"]
c("Ion library top strand runs A adapter, fragment, P1 complement",
  (lib.segs[0].top, lib.segs[-1].top), (ION_A_BODY, revcomp(ION_P1_BODY)))
c("The A adapter ends in the TCAG key", ION_A_BODY.endswith("TCAG"), True)
c("The fragment carried into the library is the one created by fragmentation",
  graph.materials["ion_fragments"].state.strands["top"].segs[0].name in [s.name for s in lib.segs], True)
c("Ion library choice is a recorded user decision", graph.publishable, True)
c.report()
