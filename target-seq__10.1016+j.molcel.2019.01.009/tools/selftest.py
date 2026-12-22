#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/'lib')]
from checks import Check,Source,have
from storage import sources_root
import chem as M
c=Check()
s=Source(sources_root()/H.parent.name/'j.molcel.2019.01.009_PMC6436961.xml.txt','Published original; see local ref/MANIFEST.md')
if have(c,s):
 text=''.join(s.path.read_text().split()).lower()
 c('sourceISPCR',(M.ISPCR).lower() in text,True)
 c('physicalTSO RNA/LNA',(M.TSO_BASES[:-3]+'rGrG+G').lower() in text,True)
 c('nativeCS1tag',(M.CS1).lower() in text,True)
 c('nativeCS2tag',(M.CS2).lower() in text,True)
if have(c,s):c('whole source DT IUPACstrand',''.join(p.top for p in M.DT).lower() in text,True)
graph = M.protocol_graph()
transcriptome = graph.sequencing['transcriptome_library']
genotype = graph.sequencing['genotype_library']
c('pooled transcriptome retains both primer tails',
  (transcriptome.library.segments[0].top, transcriptome.library.segments[-1].top),
  (M.P5, M.revcomp(M.P7)))
c('NextSeq acquisition declares only 75-base Read 1',
  (transcriptome.acquired_roles, dict(transcriptome.read_lengths)), (('Read 1',), {'Read 1': 75}))
c('MiSeq pairs have source-derived contacts and a separately declared index',
  (tuple(primer.seq for primer in genotype.primers), tuple(row.read for row in genotype.unplaced_reads)),
  ((M.CS1, M.CS2), ('Index 1 (i7)',)))
c.report()
