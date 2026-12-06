#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import ddrad as D
from checks import Check
c=Check(); c.section("source transcription")
c("published P1.1", D.P1_TOP, "ACACTCTTTCCCTACACGACGCTCTTCCGATCTGCATG")
c("published P1.2", D.P1_BOTTOM, "AATTCATGCAGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT")
c("published P2.1", D.P2_TOP, "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT")
c("published P2.2", D.P2_BOTTOM, "CGAGATCGGAAGAGCGAGAACAA")
graph = D.protocol_graph()
pcr = graph.steps["library_pcr"]
precursor = graph.materials[pcr.inputs[0].material].state
top = precursor.strands["P1-to-P2"].segs
bottom = precursor.strands["P2-to-P1"].segs
c("PCR1 contact uses the retained P1 interval", list(pcr.geometry.template), top[:4])
c("Pre-PCR strands retain the source P2 fork",
  (''.join(part.top for part in top[-3:]), ''.join(part.top for part in bottom[:2])),
  (D.P2_BOTTOM, D.P2_TOP))
c.report()
