#!/usr/bin/env python3
"""Check source-specific modified hairpin transcription in an original."""
from pathlib import Path
import sys,re
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem as P
from checks import Check,Source,have
from storage import sources_root
c=Check()
graph = P.protocol_graph()
retained = graph.materials["captured"].state.strands["hairpin-connected DNA"].segs
joined = graph.materials["dual"].state.strands["capture construct"].segs
c("Adapter 2 joins the retained copy without replacing adapter 1 or its UMI",
  joined[:len(retained)], retained)
c("The appended adapter 2 retains both stem arms, the dU loop and dT",
  "".join(segment.top for segment in joined[-4:]), P.ADAPTER2)
s=Source(sources_root()/"trael-seq__10.1371+journal.pbio.3000886/journal.pbio.3000886_PMC8021198.xml.txt","Published PLOS Methods adapter sequences")
if have(c,s,label="TrAEL published modified hairpins"):
 text=re.sub(r"\s+","",s.path.read_text())
 c("source adapter1 biotin-bearing sequence",P.ADAPTER1.replace("ATTGGCCTGCGC","ATTGGCC[BtndT]GCGC") in text,True)
 c("source adapter2 terminal phosphorothioate",P.ADAPTER2[:-1]+"*"+P.ADAPTER2[-1] in text,True)
test = graph.steps["test_pcr"].geometry
amp = graph.steps["indexed_pcr"].geometry
c("Test and main PCR use the same local contacts",
  (test.forward_hit, test.reverse_hit), (amp.forward_hit, amp.reverse_hit))
c("Universal and index primers occupy opposite 33 and 32 base sites",
  (amp.forward_hit.end - amp.forward_hit.start, amp.reverse_hit.end - amp.reverse_hit.start),
  (33, 32))
c("Reverse primer register crosses the represented dA/adapter-2 join",
  amp.reverse_hit.covers, (P.ENDPREP_TAIL.name, "adapter 2 arm before dU4"))
plan = graph.sequencing["submitted_library"]
c("Full-ended amplicon is retained after cleanup and submission",
  tuple(graph.materials["submitted_library"].state.strands["top"].segs),
  tuple(plan.library))
c("Compatible Read 1 entry reports the copied UMI first",
  P.sp.locate(plan.library, plan.primers[0]).reads_from, "template: copied UMI")
c.report()
