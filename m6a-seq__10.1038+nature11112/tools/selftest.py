#!/usr/bin/env python3
"""m6A-seq suite.

The final library is a role-only endpoint (no sequence segments or identifier
features), so no transcription check applies here; graph validity is enforced
when build_page.py renders the protocol graph.
"""
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
from checks import Check
from m6a_seq import protocol_graph

graph = protocol_graph()
check = Check()
check("Polyadenylated and other input RNA are separate molecular groups",
      set(graph.materials["rna"].state.strands), {"poly(A) RNA", "other RNA"})
bound = graph.materials["bound"].state.strands["molecule"]
eluted = graph.materials["enriched"].state.strands["molecule"]
check("Competitive elution retains the RNA fragment and changes its binding state",
      (bound.segs == eluted.segs, bound.label, eluted.label),
      (True, "antibody-bound RNA", "Released RNA after competition"))
check.report()
