#!/usr/bin/env python3
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
from checks import Check
from chemdraw import workflow_from_protocol_graph
import ovation_rna_seq_v2 as model

c = Check()
graph = model.protocol_graph()
c("finished graph is publishable", graph.publishable, True)
c.raises("compact route cannot conceal a molecule-changing reaction",
         lambda: workflow_from_protocol_graph(
             graph, "library", omit_unchanged=frozenset({"library_pcr"})))
c.report()
