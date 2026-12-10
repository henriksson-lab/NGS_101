#!/usr/bin/env python3
"""Pin the defining2012 times without silently using the2013 oxidation variant."""
import re
from pathlib import Path
import sys
import xml.etree.ElementTree as ET
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/'lib')]
import chem as M
from storage import data_root
from checks import Check,Source,have
c=Check()
s=Source(data_root()/'sources'/H.parent.name/'j.cell.2012.04.027_PMC3589129.xml.txt','Yu2012 defining ExperimentalProcedures')
if have(c,s,label='TAB defining2012 reaction methods'):
 text=s.path.read_text();text=text[text.index('Glucosylation and Oxidation of Genomic DNA'):]
 times=re.findall(r'reaction was incubated at 37\s*°C for ([\d.]+) h',text)
 c('defining glucosylation/oxidation minutes',[int(float(t)*60) for t in times[:2]],[M.GLUCOSYLATION_MIN,M.OXIDATION_2012_MIN])
plan = M.protocol_graph().sequencing['h1_submission']
for layout in plan.deposited_reads:
 source = Source(s.path.with_name(layout.accession + '.xml'), M.ENA_RUN_XML + layout.accession)
 if have(c, source):
  run = ET.parse(source.path)
  starts = {item.findtext('READ_TYPE'): int(item.findtext('BASE_COORD'))
            for item in run.findall('.//READ_SPEC')}
  experiment = run.find('.//EXPERIMENT_REF')
  c(layout.accession + ' belongs to the selected H1 experiment',
    experiment.get('accession'), 'SRX131673')
  c(layout.accession + ' declared forward span',
    dict(layout.reads)['Read 1'], starts['Reverse'] - starts['Forward'])
source = Source(s.path.with_name('sra-SRX131673-full.xml'), M.H1_SRA_XML)
if have(c, source, label='Matched NCBI H1 read statistics'):
 records = ET.parse(source.path)
 for run in records.findall('.//RUN'):
  c(run.get('accession') + ' stores both mates at a fixed 50 bases',
    [(read.get('average'), read.get('stdev')) for read in run.findall('.//Statistics/Read')],
    [('50', '0'), ('50', '0')])
for stage, expected in (('protected', ('AAGCGAT', 'AAGCGAT', 'AAGCGAT')),
                        ('oxidized', ('AAGCGAT', 'AAGCGAT', 'AAGCGAT')),
                        ('converted', ('AAGUGAT', 'AAGUGAT', 'AAGCGAT')), ('copied', ('AAGTGAT', 'AAGTGAT', 'AAGCGAT'))):
 scene = M.sites(stage, include_controls=False)
 c(f'The {stage} CpG context preserves the flanking G',
   tuple(strand.segs[1].top for name, strand in scene.strands.items() if not name.endswith('opposite strand')),
   expected)
c('Protected 5gmC persists through conversion on the physical original',
  tuple(M.tab_path('5hmC').after(i) for i in range(5)),
  ('5hmC', '5gmC', '5gmC', '5gmC', 'C'))
c('5mC oxidizes before its bisulfite-derived uracil is copied as T',
  tuple(M.tab_path('5mC').after(i) for i in range(5)),
  ('5mC', '5mC', '5caC', 'U', 'T'))
c.report()
