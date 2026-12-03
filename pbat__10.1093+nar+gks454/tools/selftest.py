#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import pbat
from checks import Check
c=Check(); c.section("Miura et al. source transcription")
c("BioPEA2", pbat.BIOPEA2, "ACACTCTTTCCCTACACGACGCTCTTCCGATCT")
c("PE-reverse", pbat.PE_REVERSE, "CAAGCAGAAGACGGCATACGAGAT")
c("Primer-3", pbat.PRIMER3,
  "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT")
graph = pbat.protocol_graph()
completion = graph.steps["primer3_extension"].geometry
c("Primer-3 extension reproduces the final representative strand",
  completion.product().top().upper(), pbat.FINAL_LIBRARY.top().upper())
c("Exonuclease I uses the transferred duplex supernatant",
  graph.steps["exoi_treatment"].inputs[0].material, "transferred_duplex")
c.report()
