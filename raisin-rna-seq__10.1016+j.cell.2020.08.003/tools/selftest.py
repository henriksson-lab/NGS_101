#!/usr/bin/env python3
from pathlib import Path
import sys,re
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
import chem
from build_page import render_page
from presentation_audit import placeholder_outputs, sequencing_end_problems
from readout_order import early_output_views
from tagmentation import check_canonical_gapped_duplexes
from checks import Check,Source,have
from storage import sources_root
c=Check();g=chem.protocol_graph()
src=Source(sources_root()/HERE.parent.name/'j.cell.2020.08.003_PMC8358727.xml.txt','published2020 KeyResourcesTable')
if have(c,src,label='published SMART oligos'):
 text=re.sub(r'\s+','',src.path.read_text())
 for name,sequence in [('RT primer',chem.RAISIN_RT_PRIMER),('locked TSO',chem.RAISIN_LOCKED_TSO),('PCR primer',chem.RAISIN_PCR_PRIMER)]:c(name+' source transcription',sequence in text,True)
c('First copy uses actual switched ss target',
  g.steps['preamp_first_copy'].inputs[0].material,'switched')
c('The locked TSO enters reverse transcription and supplies template switching in the same tube',
  (g.steps['reverse_transcribe'].inputs[2].material, g.steps['template_switch'].inputs[1].material),
  ('locked_tso', 'rt_tso'))
c('Paired amplification uses the first-copy intermediate',
  g.steps['preamp'].inputs[0].material,'paired_preamp')
check_canonical_gapped_duplexes(g.materials["tagged"].state)
c("Index PCR receives the gap-completed reference", g.steps["library_pcr"].geometry.template is
  g.materials["gap_filled"].state, True)
plan = g.sequencing["submitted_pool"]
c("Both inner contacts survive in the pooled library",
  tuple(chem.sp.locate(plan.library, primer).strand for primer in plan.primers),
  ("bottom", "top"))
c("Native cycle acquisition stays open", plan.acquisition_unspecified, True)
page = render_page()
c("Both physical outer ends remain under review", len(sequencing_end_problems(page)), 1)
c("The open route carries sequence in every output", placeholder_outputs(page), [])
c("The plate pool and folded production diagrams precede the sequencing readout",
  ("Pool 384 indexed wells for NextSeq 500" in page, early_output_views(page)), (True, ()))
c.report()
