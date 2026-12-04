#!/usr/bin/env python3
"""Source-transcription checks for SNARE-seq."""
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem as P
from checks import Check
c=Check()
# Supplementary Table 4, Nextera-R1-rc-polyA (63 nt after /5Phos/).
c("source splint", P.SPLINT, "CTGTCTCTTATACACATCTGACGCTGCCGACG" + "A" * 31)
c("RNA and accessibility outputs", len(P.FINAL_LIBRARIES), 2)
graph = P.protocol_graph()
finish = graph.steps["finish_rna"]
c("RNA index PCR accepts two oligo contributions",
  tuple(graph.materials[port.material].kind for port in finish.inputs
        if port.role is P.InputRole.STRUCTURAL), (P.MaterialKind.OLIGO,) * 2)
c("RNA index PCR geometry draws the tagmented precursor produced upstream",
  finish.geometry.template is graph.materials["rna_tagged"].state, True)
c.report()
