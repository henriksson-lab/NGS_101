#!/usr/bin/env python3
"""Optional transcription checks against original pex2423v1 attachment."""
from pathlib import Path
import sys
H=Path(__file__).resolve().parent
sys.path[:0]=[str(H),str(H.parents[1]/'lib')]
from checks import Check,Source,have
from storage import sources_root
import chem as P
c=Check()
s=Source(sources_root()/H.parent.name/'3b3ac9309196696067b340eb.xlsx.txt','LiMCA pex2423v1 original attached LiMCAOligos workbook')
if have(c,s,label='LiMCA original oligos'):
 text=s.path.read_text()
 for name,seq in [('META20_1',P.META20_1),('META20_2',P.META20_2),('META40_1',P.META40_1),('META40_2',P.META40_2),('ME19',P.ME19),('UDP5example',P.UDP5),('UDP7example',P.UDP7),('sourceTSO',P.TSO_DNA+'rGrG+G')]:c(name+' matches original workbook',seq in text,True)
g=P.protocol_graph()
pcr=g.steps['meta_pcr']
ports=tuple(port.material for port in pcr.inputs if port.role is P.I.STRUCTURAL)
c('META20 PCR continues with primers carried from its initial extension',
  tuple(g.producer_of(port).id for port in ports),('meta_extend','meta_extend'))
extension_ports=tuple(port.material for port in g.steps['meta_extend'].inputs if port.role is P.I.STRUCTURAL)
c('META20 opposing roles enter extension from one pool inventory',
  tuple(g.producer_of(port).id for port in extension_ports),('meta20_roles','meta20_roles'))
c('META20 is a pool, without a single-species geometry claim',pcr.geometry.symmetric_species,False)
c.report()
