#!/usr/bin/env python3
"""Direct whole modified-hairpin transcription from the defining article."""
from pathlib import Path
import re
import sys
H=Path(__file__).resolve().parent
sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import end_seq as M
from checks import Check, Source, have
from chemdraw import revcomp
from storage import data_root
c=Check()
source=Source(data_root()/"sources"/H.parent.name/"j.molcel.2016.06.034_PMC6299834.xml.txt", "defining article Experimental Procedures END-seq")
if have(c,source,label="published modified END-seq hairpins"):
    text=source.path.read_text()
    for i,adapter in ((1,M.A1),(2,M.A2)):
        match=re.search(r"ENDseq-adaptor-"+str(i)+r", 5′-Phos-(.*?)-3′",text)
        written=re.sub(r"\s+", "", match.group(1)) if match else ""
        tokens=re.findall(r"\[Biotin-dT\]|[ACGTU]",written)
        c("published adaptor"+str(i)+" full bases",adapter.sequence,"".join("T" if x=="[Biotin-dT]" else x for x in tokens))
        c("published adaptor"+str(i)+" biotin-dT positions",adapter.biotin_dt,tuple(j for j,x in enumerate(tokens) if x=="[Biotin-dT]"))
graph = M.protocol_graph()
pcr = graph.steps["index_pcr"]
library = graph.sequencing["library"].library
retained_products = ("tagged", "recovered", "fragments", "captured", "repaired2",
                     "tailed2", "double_hairpin")
c("The source proximal arm survives recovery, shearing, capture and distal preparation",
  tuple(identifier for identifier in retained_products
        if any(segment.top == M.A1_RETAINED
               for segment in graph.materials[identifier].state.strands["molecule"].segs)),
  retained_products)
c("The two candidate primers bind the actual USER-opened strands",
  tuple(binding.anneal_nt for binding in pcr.geometry.bindings()), (32, 20))
c("The retained library has the two proposed PCR-added outer arms",
  (library.segments[0].top, library.segments[-1].top),
  (M.PCR_FORWARD.segments[0].top, revcomp(M.PCR_REVERSE.segments[0].top)))
c("The proposed Read 1 contact leads directly to the break-derived insert",
  M.sp.locate(library, M.SEQ_PRIMERS[0]).end, library.span("Break-to-shear genomic insert")[0])
c("The sequencing allocation carries the same PCR product into the final library",
  (graph.steps["allocate_quantification"].inputs[0].material, graph.materials["library"].state),
  ("amplified_library", graph.materials["amplified_library"].state))
c.report()
