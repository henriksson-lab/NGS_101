#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/'lib')]
from checks import Check,Source,have
from chemdraw import revcomp
from illumina import P5,P7
from seqprimers import locate
from storage import sources_root
import chem as M
c=Check()
graph=M.protocol_graph()
plan=graph.sequencing['library']
parts=tuple(plan.library)
c('P5 and P7 bound the indexed reference', (parts[0].top, parts[-1].top),
  (P5, revcomp(P7)))
c('both read contacts enter the genomic insert', tuple(
    locate(plan.library,primer).reads_from for primer in plan.primers if primer.role.startswith('Read')),
  ('genomic insert','genomic insert'))
c('reference N701 is encoded on the reciprocal strand', parts[-2].top,
  revcomp(M.N701_BASES))
c('normalized library remains single-stranded', len(graph.materials['library'].state.strands),1)
c('the kit alone does not declare an acquisition',plan.acquisition_unspecified,True)
s=Source(sources_root()/H.parent.name/'illumina_15031942_07_nextera-xt-product-documentation.pdf.txt','Original printed vendor revision; see ref/MANIFEST.md')
if have(c,s):
 text=''.join(s.path.read_text().split())
 c('printed source identity','15031942v07' in text,True)
 for term in ['0.1NNaOH', 'LNW1', 'LNS1']:c('source reagent/geometry '+term,term in text,True)
c.report()
