#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import sci_plex as P
from checks import Check
c=Check()
c.section("sci-Plex identity roles")
c("cell identity is structured",any(s.feature and s.feature.role=="cell_barcode" for s in P.FINAL_LIBRARY))
graph=P.protocol_graph()
c("The recovered pooled pellet goes through the reported storage step before RT",
  (graph.steps["hold_pilot_pellet"].inputs[0].material, graph.steps["sci_rna_rt"].inputs[0].material),
  ("nuclei_pellet", "stored_pilot_pellet"))
c("First-indexed hash and transcript copies both enter the re-pooling step",
  graph.steps["redistribute_after_rt"].inputs[0].material,"first_index_copies")
c("One pooled library is sequenced",tuple(graph.sequencing),("library",))
c.report()
