#!/usr/bin/env python3
"""Source transcription: construction/pairing are enforced by native model."""
from pathlib import Path
import sys,re
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/'lib')]
import chem
from checks import Check,Source,have
from storage import sources_root
from seqprimers import locate
c=Check();src=Source(sources_root()/'scsplat__10.1101+2021.10.14.464375'/'s41598-022-09798-2_supp_41598_2022_9798_MOESM1_ESM.pdf.txt','Published SupplementaryTableS1')
if have(c,src,label='Published scSPLAT oligo table'):
 t=src.path.read_text();c('Blocked representative SSO_H1',re.search(r'SSO_H_1\s+5AmMC6/([ACGTH]+)',t)[1],chem.SSO_TAIL+chem.SSO_H_1_BARCODE+chem.H8)
 c('ss1a arm plus random hexamer',re.search(r'ss1a\s+5[’\']AmMC6/([ACGTN]+)/3[’\']AmMo',t)[1],chem.SS1A)
 c('ss1b phosphate and amine block',re.search(r'ss1b\s+5[’\']Phos/([ACGT]+)/3[’\']AmMo',t)[1],chem.SS1B)
graph=chem.protocol_graph()
plan=graph.sequencing['k562_batch1_lane_stock']
c('Reciprocal copying preserves both primer-defined ends',
  (plan.library.top()[:len(chem.il.P5)], plan.library.top()[-len(chem.il.P7_RC):]),
  (chem.il.P5, chem.il.P7_RC))
c('The read sites enter at the cell barcode and opposite genomic end',
  tuple(locate(plan.library,primer).reads_from.split(' / ')[-1].rstrip("'")
        for primer in plan.primers),
  ('cell barcode','Klenow copy of converted DNA'))
c('Both bead selections and the sequencing-pool split carry the indexed strand',
  all(graph.materials[key].state is plan.library for key in
      ('amplified','pcr_cleanup_first_retained','library','sequencing_pool')),True)
c.report()
