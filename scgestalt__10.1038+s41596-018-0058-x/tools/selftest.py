#!/usr/bin/env python3
"""Optional transcription against the selected published original."""
from pathlib import Path
import sys,re
H=Path(__file__).resolve().parent
sys.path[:0]=[str(H),str(H.parents[1]/'lib')]
from checks import Check,Source,have
from storage import sources_root
import chem as P
from build_page import render
from presentation_audit import sequencing_end_problems, split_graph_flows
c=Check()
s=Source(sources_root()/H.parent.name/'s41596-018-0058-x_PMC6279253.xml.txt','Selected published original source; see native migration bounded record')
if have(c,s,label='Original source transcription'):
 compact=re.sub(r'\s+','',s.path.read_text())
 for name,seq in [('GP6',P.GP6.top()),('GP12N9diversity',P.GP12.top()),('PE1Sa',P.PE1SA.top()),('PE1Sb',P.PE1SB.top()),('R2PCR',P.R2_PCR.top())]:c(name+' sourceprimertranscription',seq in compact,True)
supp = Source(s.path.with_name('s41596-018-0058-x_41596_2018_58_MOESM1_ESM.pdf.txt'),
              'Published Supplementary Table 2')
if have(c, supp):
 c('Supplementary Table 2 prints the complete ix1 primer',
   P.R1_PCR_IX1.top() in re.sub(r's+', '', supp.path.read_text()), True)
graph = P.protocol_graph()
c('Both final libraries have the same source printed PCR ends',
  tuple((plan.library.segments[0].top, plan.library.segments[-1].top)
        for plan in graph.sequencing.values()),
  ((P.P5, P.revcomp(P.P7)), (P.P5, P.revcomp(P.P7))))
c('Both final lineage PCR contacts bind the retained nested amplicon',
  tuple(binding.anneal_nt for binding in graph.steps['lineage_final_pcr'].geometry.bindings()),
  (14, 15))
lineage = graph.sequencing['lineage_sequencing_stock'].library
c('The compatible lineage Read 1 footprint ends at the GP12 diversity tract',
  P.sp.locate(lineage, P.sp.NEXTERA['R1']).reads.startswith('N' * 9), True)
page = render()
c('Both visible sequencing ends are supported by the connected library workflow',
  (sequencing_end_problems(page), split_graph_flows(page)), ([], []))
c.report()
