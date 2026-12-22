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
  tuple(port.material for port in finish.inputs
        if port.role is P.InputRole.STRUCTURAL
        and graph.materials[port.material].kind is P.MaterialKind.OLIGO),
  ("rna_finish_p5", "rna_finish_p7"))
c("RNA library PCR receives the neutralized tagmentation preparation",
  finish.inputs[0].material, "rna_neutralized")
c("RNA index PCR draws the neutralized template",
  finish.geometry.template is graph.materials["rna_neutralized"].state, True)
# Macosko et al. 2015 Table S6 (delegated RNA library PCR): P5-TSO_Hybrid and Nextera_N701.
import illumina as il, nextera as nx
c("P5-TSO Hybrid transcription", il.P5 + P.READ1_CUSTOM,
  "AATGATACGGCGACCACCGAGATCTACACGCCTGTCCGCGGAAGCAGTGGTATCAACGCAGAGTAC")
c("Nextera_N701 transcription", nx.n7xx_primer("TCGCCTTA"),
  "CAAGCAGAAGACGGCATACGAGATTCGCCTTAGTCTCGTGGGCTCGG")
c.report()
