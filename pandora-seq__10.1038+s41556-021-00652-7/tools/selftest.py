#!/usr/bin/env python3
from pathlib import Path
import sys,re
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
import chem
import illumina as il
import seqprimers as sp
from checks import Check,Source,have
from storage import sources_root
c=Check();g=chem.protocol_graph()
c('PCR geometry retains actual first-strand target',g.steps['library_pcr'].geometry.template is g.materials['first_strand'].state,True)
c('RT preserves separate RNA template material',g.materials['rt_rna'].id in g.steps['reverse_transcribe'].outputs,True)
three = g.materials['three_adapter'].state.strands['donor'].segs[0]
five = g.materials['five_adapter'].state.strands['donor'].segs[0]
retained_rna = g.materials['rt_rna'].state.strands['RNA']
c('The same selected adapter arms pass through both ligations into the retained RNA',
  retained_rna.segs[0] == five and retained_rna.segs[-1] == three, True)
plan = g.sequencing['library']
c('RT primer is the full copy of the physical 3′ adaptor', chem.RT_PRIMER.top(), chem.revcomp(three.top))
c('both inferred ends are carried from the PCR product into the gel-purified library',
  (plan.library is g.materials['amplified'].chemical_state,
   plan.library.top().startswith(il.P5), plan.library.top().endswith(il.P7_RC)),
  (True, True, True))
c('Read 1 starts at the small-RNA insert',
  sp.locate(plan.library, chem.SEQ_PRIMERS[0]).reads_from, 'Small-RNA insert')
c('only somatic Read 1 is assigned as acquired',
  (dict(plan.read_lengths), plan.acquired_roles, plan.unassigned_roles),
  ({'Read 1': 50}, ('Read 1',), ('Index 1 (i7)',)))
c('the physical index span has no inferred fixed width',
  tuple(part.is_role_token() for part in plan.library if part.feature == chem.SAMPLE), (True,))
c.report(exit_on_fail=True)
