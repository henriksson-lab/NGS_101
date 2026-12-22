#!/usr/bin/env python3
"""Source transcription against cached originals; source absence skips these checks."""
from pathlib import Path
import sys,re
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
from checks import Check,Source,have
from storage import sources_root
import chem as P
c=Check()
s=Source(sources_root()/H.parent.name/"s41592-019-0548-y_PMC6765407.xml.txt","Published HDST Bead production121")
if have(c,s,label="originalHDST assembled-primer components"):
 text=s.path.read_text();flat=re.sub(r"\s+","",text)
 c("source-written precursor skeleton",P.PRECURSOR_WRITTEN in flat,True)
 c("both source completed bridges",P.B12 in text and P.B34 in text,True)
 first=int(re.search(r"a (\d+) bp .Spatial barcode pool.",text)[1])
 second,third=map(int,re.search(r"adding (\d+) bp and (\d+) bp pools",text).groups())
 umi=int(re.search(r"a (\d+) bp unique molecular identifier",text)[1])
 parts=P.identity_parts()
 c("physical source barcode/UMIwidths, distinct from preprocessing",tuple(len(parts[i].top) for i in (0,2,4,5)),(first,second,third,umi))
graph = P.protocol_graph()
captured = graph.materials["capture_out"].state
first_cdna = graph.materials["rt_out"].state
tail_span = captured.strands["bead DNA"].span("dT20")
c("The representative RNA poly(A) window remains paired to bead dT20 during copying",
  [(state.strands["RNA"].span("RNA poly(A) window"),
    state.strands["bead DNA"].span("dT20")) for state in (captured, first_cdna)],
  [(tail_span, tail_span), (tail_span, tail_span)])
plan = graph.sequencing["library"]
library = plan.library
c("indexed duplex starts at InPE1.0 and carries the complementary P7 terminus",
  (library.top().startswith(P.INPE1_ORDER), library.top().endswith(P.il.P7_RC)),
  (True, True))
second_cdna = graph.materials["second_rt_copy_out"].state.strands["second cDNA"]
c("second RT copies the three adapter bases omitted from its primer",
  "".join(part.top for part in second_cdna.segs[:2]), P.INPE2_ORDER)
c("published index-primer tail starts within the completed Read 2 arm",
  P.INPE2_ORDER[:len(P.INDEX_TAIL)], P.INDEX_TAIL)
c("primer sites enter the spatial barcode and transcript respectively",
  tuple(P.sp.locate(library, primer).reads_from for primer in plan.primers),
  ("barcode1", "Antisense transcript cDNA"))
c("sequencing load preserves the recovered duplex",
  graph.materials["library"].state is graph.materials["recovered_library"].state, True)
c.report()
