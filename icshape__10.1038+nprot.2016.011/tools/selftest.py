#!/usr/bin/env python3
"""Optional checks against explicitlyidentified defining published originals."""
from pathlib import Path
import sys,re
H=Path(__file__).resolve().parent
sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem as P
from checks import Check,Source,have
from storage import sources_root
c=Check()
source=Source(sources_root()/'icshape__10.1038+nprot.2016.011'/'nprot.2016.011_PMC4896316.xml.txt',"Defining published original; exact manifest identity recorded in source_reviews")
if have(c,source,label="publishedoriginaltranscription"):
    text=source.path.read_text()
    printed=re.search(r'(/5phos/DDDNN[^ ]+)',text).group(1).rstrip(';')
    c('whole interrupted sourceRTprimer',P.RT_ORDER,printed)
    p3=re.search(r'P3-Solexa PCR primer.*?5′-([ACGT ]+)-3′',text).group(1).replace(' ','')
    c('whole sourceP3',P.P3,p3)
    p5=re.search(r'P5-Solexa PCR primer.*?5′-([ACGT ]+)-3′',text,re.S).group(1).replace(' ','')
    c('whole sourceP5',P.P5,p5)
    c('source ligase1 and sequential RT/capture','T4 RNA ligase 1, high concentration' in text and text.index('Resuspend RNA samples from Step 39')<text.index('Add 10 µl of streptavidin bead solution'))
    c('nativeprimer has sourceambiguityclasses and two chemicalspacers',printed.startswith('/5phos/DDDNNAACCNNNN') and printed.count('/iSp18/')==2)
graph = P.protocol_graph()
plan = graph.sequencing["retained_library_stock"]
c("Candidate library carries both undistorted PCR primer ends",
  (plan.library.top()[:len(P.P5)], plan.library.top()[-len(P.P3):]),
  (P.P5, P.revcomp(P.P3)))
c("Read 1 enters the 13-base prefix in sequencing orientation",
  (P.sp.locate(plan.library, plan.primers[0]).reads_from,
   tuple(part.top for part in plan.library if part.feature)),
  ("UMI4", ("NNNN", "ACCT", "NNHHH")))
c("Both UMI intervals stay part of one molecular identifier",
  tuple(part.feature.group for part in plan.library if part.feature and part.feature.role == "umi"),
  ("icshape.umi", "icshape.umi"))
c("The 75 bases are the selected read recommendation",
  (plan.read_lengths, plan.read_length_basis), ({"Read 1": 75}, "recommended"))
c.report()
