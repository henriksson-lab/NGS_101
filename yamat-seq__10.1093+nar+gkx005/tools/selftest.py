#!/usr/bin/env python3
"""Source transcription; native construction owns geometry invariants."""
import sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
from checks import Check, Source, have
from storage import sources_root
import chem
from seqprimers import locate
c=Check()
s=Source(sources_root()/'yamat-seq__10.1093+nar+gkx005'/'nar_gkx005_PMC5605243.xml.txt',
         'Published PMC5605243 Methods, Y-shaped adapter design')
if have(c,s):
    text=''.join(s.path.read_text().split())
    c('Y3 ordered phosphate/ddC transcription', '5phos/'+chem.Y3_SEQUENCE+'/3ddC' in text)
    for base in 'AGCU':
        c('Y5-'+base+' DNA/RNA transcription', chem.Y5_DNA+'g'+base.lower() in text)
    c('Synthetic tRNA-Asp/GUC representative transcription', '/5Phos/'+chem.SYNTHETIC_TRNA in text)
    c('Native ligation control corroborates common primer arms',
      (chem.RP1.top() in text, chem.RPI.top().replace('NNNNNN', 'CGTGAT') in text), (True, True))
    c('The source identifies the 13-base Y5-derived read prefix',
      '3΄-terminalsequences(13nt)ofY-5΄-ADadapter' in text, True)
graph = chem.protocol_graph()
plan = graph.sequencing['sequencing_handoff']
r1 = locate(plan.library, plan.primers[0])
c('The Read 1 footprint ends at the 13-base Y5 extension',
  (r1.free5, r1.reads_from, len(plan.library.segments[2])),
  (0, 'First 13 bases of Read 1 (Y5 extension)', 13))
c('The library selected and loaded retains both inferred outer arms',
  (plan.library.top().startswith(chem.P5), plan.library.top().endswith(chem.revcomp(chem.P7)),
   graph.materials['amplified'].state is graph.materials['sequencing_handoff'].state), (True, True, True))
c('Native library body is variable and the mature CCA is retained',
  (plan.library.segments[3].is_role_token(), plan.library.segments[5].top), (True, 'CCA'))
c('The terminal C copied from ddC is outside the RPI-bounded final insert',
  (chem.TRUSEQ_SMALL_RNA_RA3 in plan.library.top(),
   chem.TRUSEQ_SMALL_RNA_RA3 + 'C' in plan.library.top()), (True, False))
c('The six-base physical index stands apart from reported single-read acquisition',
  (len(chem.SAMPLE_INDEX), plan.acquired_roles), (6, ('Read 1',)))
c.report()
