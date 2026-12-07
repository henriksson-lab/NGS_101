#!/usr/bin/env python3
"""Check source-specific transcription against cached original text, not model labels."""
from pathlib import Path
import sys,re
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
from checks import Check,Source,have
from storage import sources_root
import mars_graph as P
c=Check();s=Source(sources_root()/"mars-seq__10.1126+science.1247651/scg_jaitin-sm.pdf.txt","original2014Science SupplementTableS7/S8 extract")
if have(c,s,label="original2014MARS oligos"):
 text=re.sub(r"\s+","",s.path.read_text()).replace("PCRforward","").replace("PCRreverse","")
 c("source RT1 including six X barcode and four N UMI", "".join(p.top for p in P.rt_parts()) in text.replace("X","N"),True)
 c("printed2014RT2 retained",P.RT2 in text,True)
 c("source P5/Read1 primer assembled across role-label line",P.P5_PCR in text,True)
 c("source P7/Read2 primer assembled across role-label line",P.P7_PCR in text,True)
 c("physical5P/C3blocked ix1 donor", "/5Phos/"+"".join(p.top for p in P.adapter_parts())+"/3SpC3/" in text,True)
scene = P.ivt_state()
rna = scene.strands["aRNA"]
coding = scene.strands["original promoter DNA"]
copied = "".join(segment.top for segment in rna.segs if not segment.is_role_token())
coding_end = P.Construct(coding.segs).span("T7 promoter")[1]
offset = coding_end - len(rna.segs[0])
coding_interval = coding.text()[offset:offset + len(copied)]
c("Released IVT RNA preserves its copied sequence as an independent strand",
  (copied, rna.partner, rna.col), (coding_interval.replace("T", "U"), None, 0))
c.report()
