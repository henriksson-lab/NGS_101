#!/usr/bin/env python3
"""Check the HepG2 enrichment and historical PE library route."""
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
from checks import Check
from chemdraw import revcomp
from illumina import PE_PCR_PRIMER_2, TRUSEQ_P5_FULL
from m6a_seq import READ1, protocol_graph
from seqprimers import locate

graph = protocol_graph()
check = Check()
check("Polyadenylated and other input RNA are separate molecular groups",
      set(graph.materials["rna"].state.strands), {"poly(A) RNA", "other RNA"})
bound = graph.materials["bound"].state.strands["molecule"]
eluted = graph.materials["enriched"].state.strands["molecule"]
check("Competitive elution retains the RNA fragment and changes its binding state",
      (bound.segs == eluted.segs, bound.label, eluted.label),
      (True, "antibody-bound RNA", "Released RNA after competition"))
for branch in ("ip", "input"):
    amplified = graph.materials[branch + "_amplified_cdna"].state
    loaded = graph.materials[branch + "_loaded_library"].state
    check(f"{branch}: purification and loading retain the PCR duplex", loaded, amplified)
    top = "".join(part.top for part in loaded.strands["top"].segs)
    check(f"{branch}: full PE1 and PE2-derived terminal sequences",
          (top.startswith(TRUSEQ_P5_FULL), top.endswith(revcomp(PE_PCR_PRIMER_2))),
          (True, True))
    plan = graph.sequencing[branch + "_loaded_library"]
    hit = locate(plan.library, READ1)
    check(f"{branch}: legacy Read 1 reaches the cDNA insert at cycle one",
          (hit.strand, hit.end, plan.read_lengths["Read 1"]),
          ("bottom", len(TRUSEQ_P5_FULL), 36))
check.report()
