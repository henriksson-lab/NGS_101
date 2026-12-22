#!/usr/bin/env python3
"""Published oligo transcription, including physical capture LNA notation."""
from pathlib import Path
import re
import sys
H=Path(__file__).resolve().parent
sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem as P
import nextera as nx
import seqprimers as sp
from build_page import render
from checks import Check,Source,have
from chemdraw import workflow_from_protocol_graph
from presentation_audit import measure
from storage import sources_root
c=Check();bundle=sources_root()/H.parent.name
table=Source(bundle/"s12864-023-09832-1_supp_12864_2023_9832_MOESM2_ESM.xlsx.txt","Published2023 Additionalfile2 SupplementaryTable4")
if have(c,table,label="published transferred oligos"):
    rows={x[0]:x[1].strip() for line in table.path.read_text().splitlines() if len(x:=line.split("\t"))>=2}
    c("N5 representative transferred strand",P.P5_I5_1_TRANSFERRED,rows.get("P5_i5_1_Universal_Connector_A_C15_ME"))
    c("N7 representative transferred strand",P.P7_I7_1_TRANSFERRED,rows.get("P7_i7_1_Universal_Connector_B_D15_ME"))
    c("nontransfer physical5P", "/5Phos/"+P.TN5ME_REV,rows.get("Tn5ME_Rev"))
main=Source(bundle/"s12864-023-09832-1_PMC10696879.xml.txt","Published2023 Methods179 andSequencing249–261")
if have(c,main,label="published modified capture and sequencing primers"):
    text=re.sub(r"\s+","",main.path.read_text())
    capture=re.search(r"TCGTCGGCAGCGTCAGATGTGTATAAGAGACAGNNNNNNNNXXXXXXXXXX([T+]+)VN",text)
    c("LNA marks modify the following T; nine sites after firstT3",P.CAPTURE_T30_WRITTEN,capture.group(1) if capture else None)
    for name,seq in [("R1",P.CUSTOM_R1),("R2",P.CUSTOM_R2),("I1",P.CUSTOM_I1),("I2",P.CUSTOM_I2)]:
        c("published custom "+name,seq in text,True)
g=P.protocol_graph()
route=workflow_from_protocol_graph(g,"atac_sequencing_pool",stop_steps=frozenset({"firstwell"}))
c("pooled route retains the tracked ATAC library from the first indexing well",
  route.initial.name,g.materials["firstwell_out"].label)
c("both independent recovery routes are visible",
  measure(render())["visible_workflows"], 2)
atac, hashes = g.sequencing.values()
c("both inferred amplified libraries have P5/P7 termini",
  tuple((plan.library.top().startswith(nx.P5), plan.library.top().endswith(P.revcomp(nx.P7)))
        for plan in (atac, hashes)), ((True, True), (True, True)))
c("hash VN pairing preserves all ten hash bases in the reported 199-bp product",
  (len(hashes.library), sp.locate(hashes.library, P.HASH_SEQ_PRIMERS[1]).reads_from),
  (199, "Sample hash"))
c("the physical hash R1 and I2 entries reflect the capture and PCR oligo order",
  (sp.locate(hashes.library, P.HASH_SEQ_PRIMERS[0]).reads_from,
   sp.locate(hashes.library, P.HASH_SEQ_PRIMERS[3]).reads_from),
  ("Hash UMI", "PCR P5 index"))
c("the physical ATAC I2 contact starts at T5; the source recipe discrepancy is visible",
  (sp.locate(atac.library, P.CUSTOM_SEQ_PRIMERS[3]).reads_from,
   "reports P5 before T5" in render()), ("T5 Tn5 index", True))
c("the two-level PCR handoff restores the source Tween-20 formulation",
  ("pcr_tween" in {port.material for port in g.steps["initial_extension"].inputs},
   set(g.materials) & {"pcr_water", "pcr_bsa"}), (True, set()))
c.report()
