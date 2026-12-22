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
s=Source(sources_root()/H.parent.name/'s41587-020-0497-0_41587_2020_497_MOESM3_ESM.xlsx.txt','Published SMART-seq3 Supplementary Table1; tools/get_sources.py SMART-seq3')
if have(c,s):
 text=''.join(s.path.read_text().split())
 c('native biotinylated dT primer from published Table1','/5BiosG/'+p.DT_SEQUENCE in text,True)
 c('native biotinylated N8 RNA-tail TSO from published Table1','/5Biosg/'+p.TSO_HANDLE+'N'*8+'rGrGrG' in text,True)
 c('published asymmetric forward primer',p.FWD in text,True)
t=Source(sources_root()/H.parent.name/'protocolsio_smart-seq3-protocol-36wgq5rjxgk5.pdf.txt','Author protocol V.3, printed bcq4ivyw; tools/get_sources.py SMART-seq3')
if have(c,t):
 text=''.join(t.path.read_text().split())
 c('native protected forward primer',p.FWD[:-3]+p.FWD[-3]+'*'+p.FWD[-2]+'*'+p.FWD[-1] in text,True)
 c('native protected reverse primer',p.REV[:-3]+p.REV[-3]+'*'+p.REV[-2]+'*'+p.REV[-1] in text,True)

g = p.protocol_graph()
heat = g.steps['rt_heat_treatment']
first = g.steps['preamp_copy_tso']
second = g.steps['preamp_copy_dt']
pcr = g.steps['preamp']
c('terminal RT heat treatment precedes the first PCR copy',
  (heat.inputs[0].material, first.inputs[0].material, pcr.inputs[1].material),
  (g.steps['template_switch'].outputs[0], heat.outputs[0], heat.outputs[1]))
c('native forward primer pairs across all 19 TSO handle bases', first.geometry.anneal_nt, 19)
c('the first copy supplies the second extension template', second.inputs[0].material, first.outputs[0])
c('the second copy supplies the later asymmetric PCR template', pcr.inputs[0].material, second.outputs[0])
c('copied cDNA retains the same eight-base transcript UMI on both strands',
  [[(part.feature, len(part)) for part in strand if part.feature]
   for strand in (p.FORWARD_COPY, p.REVERSE_COPY)],
  [[(p.UMI, 8)], [(p.UMI, 8)]])

sizing_split = g.steps['allocate_library_qc']
cleaned = g.steps['library_cleanup']
c('Final quality control samples one common recovered eluate',
  tuple(port.material for port in sizing_split.inputs),
  (cleaned.outputs[0],))
c('Both declared molecular classes belong to the same retained library stock',
  g.steps['represent_sequencing_classes'].inputs[0].material,
  sizing_split.outputs[-1])

for terminal, expected_umis in (("sequencing_tso_class", 1), ("sequencing_internal_class", 0)):
    plan = g.sequencing[terminal]
    c(terminal + ' keeps both flow-cell ends from the indexing primers',
      (plan.library.segments[0].top, plan.library.segments[-1].top),
      (p.nx.P5, p.nx.revcomp(p.nx.P7)))
    c(terminal + ' identifies the original transcript UMI only on the 5′ class',
      sum(part.feature == p.UMI for part in plan.library), expected_umis)
    c(terminal + ' has compatible sequencing contacts',
      p.sp.verify(plan.library, p.SEQ_PRIMERS, required_roles=tuple(primer.role for primer in p.SEQ_PRIMERS)), [])
c('Both primer families pair on each actual filled fragment class',
  len(g.steps['index_pcr'].geometry.bindings()), 4)

c.report()
