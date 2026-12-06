#!/usr/bin/env python3
from pathlib import Path
import sys,re
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
import chem
from checks import Check,Source,have
from storage import sources_root
c=Check();g=chem.protocol_graph()
src=Source(sources_root()/HERE.parent.name/'j.molcel.2021.01.028_supp_mmc5.xlsx.txt','published TableS4 modified oligos')
if have(c,src,label='published modified mim oligos'):
 text=re.sub(r'\s+','',src.path.read_text())
 for label,seq in (('I1 with physical ddC','p'+chem.ADAPTER_BASES+'/ddC/'),('RT with RN and nonnucleotide spacer','pRN'+chem.RT_LEFT+'/iSp18/'+chem.RT_BIND),('forward phosphorothioate',chem.MIM_FORWARD[:-1]+'*C'),('reverse phosphorothioate',chem.MIM_REVERSE[:-1]+'*G')):
  c(label+' source transcription',seq in text,True)
extension=g.steps['first_library_extension']
circle=g.materials['pcr_aliquot']
first_copy=g.materials['first_library_copy']
c('First PCR extension uses the circle sample',extension.inputs[0].material,circle.id)
c('Circle sample retains the native closed drawing',circle.state.rows(),
  g.materials['circular_cdna'].state.rows())
c('First-copy product retains the known reverse-primer site',
  chem.revcomp(chem.MIM_REVERSE[30:]) in first_copy.chemical_state.top(),True)
second_copy=g.steps['indexed_reverse_extension']
c('Indexed reverse extension receives the computed first copy',second_copy.inputs[0].material,first_copy.id)
c('The full reverse 3′ site pairs on the first copy',second_copy.geometry.anneal_nt,22)
c('Later amplification receives the indexed regional copy',
  g.steps['library_pcr'].inputs[0].material,'indexed_library_copy')
contact, = g.steps['library_pcr'].geometry.contacts
c('Completion checks the retained indexed reverse strand',
  (g.steps['library_pcr'].geometry.template_id, contact.strand),
  ('indexed_library_copy', 'indexed reverse copy'))
c.report()
