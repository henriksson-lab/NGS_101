#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/'lib')]
from checks import Check,Source,have
from chemdraw import revcomp
from seqprimers import locate
from storage import sources_root
import low_input_rna as M
c=Check()
s=Source(sources_root()/H.parent.name/'manuale6420.pdf.txt','Source original manual printed E6420v6.0_01/24; see local ref/MANIFEST.md')
if have(c,s):
 text=''.join(s.path.read_text().split())
 c('manual identity','Version6.0_01/24' in text,True)
 c('printed TSO including riboguanosines',M.TSO in text,True)
 c('printed RT T30V oligo',M.RT_PRIMER in text,True)
 c('printed one-species cDNA PCR primer',M.CDNA_PCR_PRIMER in text,True)
 c('E6420 and E7335 use the same compatible trim motifs',
   all(sequence in text for sequence in (M.il.TRIM_SEEN_IN_READ1, M.il.TRIM_SEEN_IN_READ2)),True)
guide = Source(sources_root() / H.parent.name / 'manuale7335_v8_0_6_24.pdf.txt',
               M.OLIGO_GUIDE)
if have(c, guide):
 text = ''.join(guide.path.read_text().split())
 c('E7335 companion revision','Version8.0_6/24' in text,True)
 hairpin = M.HAIRPIN.sequence.replace('U','dU')
 c('Printed 5′ phosphate, dU and phosphorothioate dT in the hairpin',
   '/5Phos/' + hairpin[:-1] + '-s-' + hairpin[-1] in text,True)
 for primer in (M.UNIVERSAL, M.INDEXED):
  strand = primer.top()
  c('Printed '+primer.name, strand[:-1]+'-s-'+strand[-1] in text, True)
g = M.protocol_graph()
plan = g.sequencing['library']
c('Both PCR-completed flow-cell boundaries survive final recovery',
  (plan.library.top().startswith(M.il.P5), plan.library.top().endswith(revcomp(M.il.P7))),
  (True, True))
c('Index 1 entry follows the completed right arm',locate(plan.library, M.SEQ_PRIMERS[1]).reads_from,
  'i7 Index 1 copy')
c('Adapted library survives terminal cleanup',g.materials['library'].state,
  g.materials['index_pcr_product'].state)
c('The displayed counts are PE recommendations and acquisition is unspecified',
  (plan.read_length_basis, plan.acquisition, dict(plan.read_lengths)),
  ('recommended', 'unspecified', {'Read 1': 75, 'Read 2': 75}))
c.report()
