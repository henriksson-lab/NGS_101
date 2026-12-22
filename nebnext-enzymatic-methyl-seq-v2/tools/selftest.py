#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/'lib')]
from checks import Check,Source,have
from storage import sources_root
import emseq as M
from build_page import render
from readout_order import early_output_views
c=Check()
s=Source(sources_root()/H.parent.name/'manuale8015.pdf.txt','Source original manual printed E8015v2.0_7/26; see local ref/MANIFEST.md')
if have(c,s):
 text=''.join(s.path.read_text().split())
 c('manual identity','Version2.0_7/26' in text,True)
 c('source Read1 trim motif',M.TRIM_READ1 in text,True)
 c('source Read2 trim motif',M.TRIM_READ2 in text,True)
 c('selected low-input branch adds carrier','Add1µlofthe' in text and 'NEBNextCarrierDNAto27µl' in text,True)
udi=Source(sources_root()/H.parent.name/'manuale3390_e3392_e3400_e3402_e3404_e3406_e3408.pdf.txt',
           'Source original LV UDI v2.0_6/26, Table 3.1')
if have(c,udi):
 text=''.join(udi.path.read_text().split())
 table=text.split('Table3.1.IndexSequences',1)[1].split('Table3.2.',1)[0]
 c('LV UDI manual revision','Version2.0_6/26' in text,True)
 c('E3390 Table 3.1 A1 i7','A1P7142'+M.E3390_A1_I7 in table,True)
 c('E3390 Table 3.1 A1 i5 and reverse complement',
   'P5109'+M.E3390_A1_I5+M.revcomp(M.E3390_A1_I5) in table,True)
graph = M.protocol_graph()
fragmented = graph.materials['fragmented'].state
c('fragmentation draws only within-source duplex partners',
  tuple((strand.name, strand.partner) for strand in fragmented.strands.values()
        if strand.partner is not None),
  tuple((name + ' bottom', name + ' top') for name in M.NAMES))
c('fragmentation displays each independent duplex as its own group',
  tuple(kind for kind, _ in fragmented.order),
  ('strand', 'strand', 'blank', 'strand', 'strand', 'blank', 'strand', 'strand'))
for name, tailed in zip(M.NAMES, M.dA_scenes(fragmented), strict=True):
 c(f'{name} keeps its paired insert through end preparation',
   (tailed.strands['top'].segs[0], tailed.strands['bottom'].partner),
   (fragmented.strands[name + ' top'].segs[0], 'top'))
 c(f'{name} has two opposed one-base 3-prime dA overhangs',
   [(end.strand, end.polarity, tailed.strands[end.strand].segs[-1].top)
    for end in tailed.overhangs], [('top', '3-prime', 'A'), ('bottom', '3-prime', 'A')])
amplicon = graph.materials['pcr_product'].chemical_state
plan = graph.sequencing['library']
library = plan.library
c('the retained sequencing diagram follows one converted PCR insert',
  (library is amplicon,
   [s.name for s in library if s.placeholder and not s.feature and not s.is_role_token()]),
  (True, ['converted sample insert']))
c('Both candidate sequencing contacts enter the converted sample',
  tuple(M.sp.locate(library, primer).reads_from for primer in plan.primers),
  ('converted sample insert', 'converted sample insert'))
c('The readout follows production', early_output_views(render()), ())
c.report()
