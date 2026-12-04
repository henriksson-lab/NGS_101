#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import r2c2 as R
from checks import Check
c=Check(); c.section("R2C2 source transcription")
c("TSO index is seven bases", len(R.CDNA.get("7-nt TSO index")), 7)
c("PCR index is eight bases", len(R.CDNA.get("8-nt Nextera A index")), 8)
c("page model shows repeated circular template", len(R.rca_construct()), 3 * len(R.CIRCLE_TEMPLATE))
human = R.protocol_graph(human=True)
sirv = R.protocol_graph()
c("B-cell RAP attaches to the FRA-tagged concatemer",
  human.steps["rapid_attach"].inputs[0].material, "rapid_tagged_concatemer")
c("Only the SIRV branch contains the historical ligation step",
  ("attach_ont_adapters" in human.steps, "attach_ont_adapters" in sirv.steps), (False, True))
c.report()
