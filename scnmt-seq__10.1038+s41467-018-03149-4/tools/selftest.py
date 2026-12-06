#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import scnmt_seq
from chemdraw import protocol_graph_panels
from checks import Check
# Native source-specific strands remain unassigned; graph construction enforces
# molecular continuity and no unverified predecessor sequence is used as a test oracle.
graph = scnmt_seq.protocol_graph()
check = Check()
check("DNA PCR premix has a rendered preparation path",
      "Combine ReadyMix with PE1.0 and iTAG primers" in protocol_graph_panels(graph), True)
check.report()
