#!/usr/bin/env python3
"""Transcription checks for the explicitly inherited2015G&T primer reference."""
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/'lib')]
from checks import Check,Source,have
from storage import sources_root
import chem as p
import illumina as il
import seqprimers as sp
from chemdraw import revcomp
c=Check()
s=Source(sources_root()/'g-t-seq__10.1038+nmeth.3370'/'zenodo895966_nmeth.3370_article.pdf.txt','Published G&T-seq2015 article, doi:10.1038/nmeth.3370, author-original from Zenodo895966; tools/get_sources.py G&T-seq')
if have(c,s):
 text=''.join(s.path.read_text().split())
 c('inherited modified TSO matches cited2015 original',p.TSO_WRITTEN in text,True)
 c('inherited capture primer matches originalT30VN shorthand',p.SMART_HANDLE+p.CAPTURE_LINKER+'T30VN' in text,True)
 c('inherited ISPCR matches original written primer',"5'-"+p.ISPCR+"-3'" in text,True)
graph = p.protocol_graph()
c("Lane pooling consumes the recovered selected library once plus independent libraries",
  tuple(port.material for port in graph.steps["pool_scbs_libraries"].inputs),
  ("dna_final_library", "peer_scbs_libraries"))
for terminal in ("rna_sequencing_pool", "dna_sequencing_pool"):
 plan = graph.sequencing[terminal]
 c(terminal + " retains P5 and P7 ends",
   (plan.library.top().startswith(il.P5), plan.library.top().endswith(revcomp(il.P7))),
   (True, True))
 c(terminal + " has oppositely oriented mate contacts",
   [sp.locate(plan.library, primer).strand for primer in plan.primers[:2]],
   ["bottom", "top"])
dna = graph.sequencing["dna_sequencing_pool"].library
c("DNA library retains a six-base synthesis-primer interval at both read entries",
  [part.top for part in dna if "random hexamer" in part.name],
  ["NNNNNN", "NNNNNN"])
c.report(exit_on_fail=True)
