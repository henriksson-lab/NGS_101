#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/'lib')]
from checks import Check,Source,have
from chemdraw import revcomp
from storage import sources_root
import ramda_seq as m
c=Check()
s=Source(sources_root()/H.parent.name/'s41467-018-02866-0_supp_41467_2018_2866_MOESM6_ESM.xlsx.txt','Published Supplementary Data3, doi:10.1038/s41467-018-02866-0; tools/get_sources.py RamDA-seq')
if have(c,s):
 rows=dict(line.split('\t',1) for line in s.path.read_text().splitlines() if '\t' in line)
 c('first NSR ordering example matches original Data3',m.FIRST_NSR_1,rows['1st_MmNSR_1'])
 c('illustrated second NSR matches original Data3',m.SECOND_NSR_2,rows['2nd_MmNSR_2'])
 first={key.removeprefix('1st_MmNSR_'):value for key,value in rows.items() if key.startswith('1st_MmNSR_')}
 second={key.removeprefix('2nd_MmNSR_'):value for key,value in rows.items() if key.startswith('2nd_MmNSR_')}
 c('Data3 pairs every first-strand order with a reverse-complement second-strand order',
   (len(set(first.values())),second=={key:revcomp(value) for key,value in first.items()}),
   (m.NSR_POOL_SIZE,True))
 predecessor=Source(s.path.parent/'Supplemental_Table_S3.doc.txt','Ozsolak et al., original Supplemental Table S3')
 if have(c,predecessor):
  ozsolak={parts[0].removeprefix('M_NSR_'):parts[1] for line in predecessor.path.read_text().splitlines()
           if (parts:=line.split()) and parts[0].startswith('M_NSR_')}
  c('RamDA first-strand orders match Ozsolak S3 by identifier',first==ozsolak,True)
c('The modeled second-strand primer copies the first-strand NSR',
  m.second_strand_contact().product().top()[-6:], revcomp(m.FIRST_NSR_1))
c.report()
