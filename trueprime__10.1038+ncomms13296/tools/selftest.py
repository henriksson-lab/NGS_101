#!/usr/bin/env python3
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
from chem import (TRUEPRIME_AMPLIFICATION_C,
                  TRUEPRIME_INACTIVATION_C,
                  TRUEPRIME_PRIMER_LENGTH_NT, protocol_graph, purified_qc_graph, workflow)
from checks import Check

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
c("The selected sequencing library preserves the amplified genomic interval",
  graph.materials["sequencing_library"].state is graph.materials["ion_wga"].state, True)
c("The study-specific Ion library requirement remains open",
  any("study_ion_library_prep" in problem for problem in graph.publication_problems()), True)
c.report()
