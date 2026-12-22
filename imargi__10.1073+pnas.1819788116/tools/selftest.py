#!/usr/bin/env python3
"""Optional source transcription, including physical linker modifications."""
from pathlib import Path
import sys,re
H=Path(__file__).resolve().parent
sys.path[:0]=[str(H),str(H.parents[1]/'lib')]
from checks import Check,Source,have
from storage import sources_root
import chem as P
import illumina as il
import seqprimers as sp
c=Check()
s=Source(sources_root()/'doi_10.1038+s41596-019-0229-4'/'s41596-019-0229-4_PMC7314528.xml.txt','Wu2019 published detailed protocol original JATS')
if have(c,s,label='iMARGI modified original oligos'):
 text=s.path.read_text();compact=re.sub(r'\s+','',text)
 c('TOP retains original PS and internalbiotin',P.TOP.replace('TCCGATCT','TCC*GA/iBiodT/CT') in compact,True)
 c('BOTTOM source bases',P.BOTTOM in compact,True)
 c('cut oligo physical inverted terminaldT',P.CUT+'/3InvdT/' in compact,True)
 c('universal primer source terminalPS',P.UNIVERSAL[:-1]+'*'+P.UNIVERSAL[-1] in compact,True)
graph = P.protocol_graph()
for aliquot in ("pilot", "production"):
    index_copy = graph.steps[f"{aliquot}_index_first"].geometry
    univ_copy = graph.steps[f"{aliquot}_universal_copy"].geometry
    c(f"{aliquot} Index primer uses the source relinearized contact strand",
      (index_copy.template.name, index_copy.anneal_nt), ("BamHI-relinearized contact strand", 25))
    c(f"{aliquot} Universal primer lands on the first Index copy",
      (univ_copy.template.name, univ_copy.anneal_nt), ("first Index-primed copy", 25))
plan = graph.sequencing["library"]
c("production PCR and gel recovery carry the same duplex into sequencing",
  all(graph.materials[key].chemical_state is plan.library
      for key in ("production_paired_template", "amplified_library", "purified_pcr", "gel_slice", "library")))
c("fixed duplex termini come from the universal and indexed primer orders",
  (plan.library.top().startswith(il.P5), plan.library.top().endswith(il.P7_RC)), (True, True))
c("the read entries recover the random linker and AluI expected CT starts",
  tuple(sp.locate(plan.library, primer).reads[:2] for primer in plan.primers[:2]), ("NN", "CT"))
c("i7 is present on the retained duplex; acquisition remains unassigned",
  (plan.acquired_roles, dict(plan.read_lengths), plan.unassigned_roles),
  (("Read 1", "Read 2"), {"Read 1": 100, "Read 2": 100}, ("Index 1 (i7)",)))
c("separate source PCR aliquots preserve the unassigned remainder",
  (P.RELINEARIZED_ELUATE_UL, P.PILOT_ALIQUOT_UL, P.PRODUCTION_ALIQUOT_UL,
   graph.materials["relinearized_remainder"].label,
   graph.terminals["relinearized_remainder"].disposition.value),
  (25, 5, 5, "15 µL residual eluate", "unresolved"))
c.report()
