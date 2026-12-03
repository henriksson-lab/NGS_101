#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent
sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem as M
from checks import Check,Source,have
from storage import sources_root
c=Check();graph=M.protocol_graph()
source=Source(sources_root()/H.parent.name/"s41467-019-11049-4_PMC6635368.xml.txt","Published RAGE Methods Targetedcapture and demultiplexing")
if have(c,source):
    text="".join(source.path.read_text().split())
    for name,value in (("sourceR1",M.R1_PRIMER),("sourceTSO",M.TSO_PRIMER)):
        c(name+" transcription",value in text,True)
adapter, receiver = graph.steps["ligate_motor"].geometry.scenes
end = adapter.ligation_ends[0]
tail = adapter.strands[end.strand].segs[-1]
c("The matched historical kit supports one inferred 3′ dT donor end",
  (end.polarity, tail.top, tail.inferred), ("3-prime", "T", True))
c("AMX receives purified dA-tailed material",
  (graph.steps["ligate_motor"].inputs[0].material, len(receiver.ligation_ends)),
  ("lsk108_end_cleanup_kept", 2))
joined = graph.materials["lsk108_ligated"].state
far_end = joined.strands["top"].span("opposite insert-derived dA")[0]
c("Unassigned opposite junction leaves the illustrated 3′ dA unpaired",
  far_end in joined.strands["bottom"].cells(), False)
c.report()
