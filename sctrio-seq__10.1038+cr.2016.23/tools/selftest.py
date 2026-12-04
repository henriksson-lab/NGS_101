#!/usr/bin/env python3
"""Source-transcription checks for scTrio-seq."""
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem as P
from checks import Check
c = Check()
c("transcript and joint DNA output libraries", len(P.FINAL_LIBRARIES), 2)
graph = P.protocol_graph()
first, second = [view.state for view in graph.annotations
                 if view.target == "rna_index_pcr" and isinstance(view.state, P.PrimerExtension)]
c("RNA kit reference has the expected two contacts", (first.anneal_nt, second.anneal_nt), (32, 33))
c("RNA kit universal reference receives the complete first copy",
  second.template.top(), first.product().top())
c.report()
