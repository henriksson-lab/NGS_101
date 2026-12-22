#!/usr/bin/env python3
"""Source-transcription checks for this protocol's native declarations."""
from pathlib import Path
import sys
H=Path(__file__).resolve().parent
sys.path[:0]=[str(H),str(H.parents[1]/'lib')]
from checks import Check,Source,have
from storage import sources_root
import chem as p
c=Check()
s=Source(sources_root()/H.parent.name/'nbt.2282_PMC3467340.xml.txt','Published defining SMART-seq article, PMC3467340; tools/get_sources.py SMART-seq')
if have(c,s):
 text=''.join(s.path.read_text().split())
 c('CDS primer matches original T(30)VN notation',p.DT_SEQUENCE.replace('T'*30,'T(30)') in text,True)
t=Source(sources_root()/H.parent.name/'nbt.2282_41587_2012_BFnbt2282_MOESM12_ESM.xls.txt','Published Supplementary Table1; tools/get_sources.py SMART-seq')
if have(c,t):
 c('original Table1 explicitly states single-end acquisition','sequenced from a single-end of the fragments' in t.path.read_text(),True)

vendor = Source(sources_root()/H.parent.name/'source_pdf_e4d8cd11a3afee8c8274.pdf.txt',
                'Epicentre Lit307 original via the protocol source manifest')
if have(c,vendor):
    orders = "".join(vendor.path.read_text().split())
    for name in ('PRIMER_1', 'PRIMER_2', 'ADAPTOR_1', 'ADAPTOR_2', 'EPICENTRE_R1', 'EPICENTRE_R2'):
        c(name + ' matches Lit307', getattr(p, name) in orders, True)

graph = p.protocol_graph()
filled = graph.materials['initially_extended'].state
terminal = graph.materials['indexed'].state
c('extension keeps the tagged cDNA interior',
  filled.segments[2], graph.materials['tagged'].state.strands['read_1_transfer'].segs[2])
c('PCR preserves the filled fragment between the two cluster tails',
  tuple(terminal.segments[1:-1]), tuple(filled.segments))
c('both cluster arms derive from the historical adaptor primer orders',
  (terminal.top().startswith(p.ADAPTOR_1 + p.ME),
   terminal.top().endswith(p.revcomp(p.ADAPTOR_2 + p.ME))), (True, True))
c('the displayed Epicentre Read 1 contact ends immediately before cDNA',
  p.sp.locate(terminal, p.SEQ_PRIMERS[0]).end, terminal.offset('left cDNA edge'))
c.report()
