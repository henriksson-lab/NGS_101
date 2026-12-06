#!/usr/bin/env python3
"""Optional transcription against the selected published original."""
from pathlib import Path
import sys,re
H=Path(__file__).resolve().parent
sys.path[:0]=[str(H),str(H.parents[1]/'lib')]
from checks import Check,Source,have
from chemistry_validation import check_graph, Status
from storage import sources_root
import chem as P
c=Check()
first, second = P.preamp_extensions()
start, end = first.site()
c('Oligo_dTGT uses the B spacer and complete original poly(A) tail',
  first.template.top()[start:end], 'AC' + 'A' * 29)
c('first copy preserves the printed 30 dT residues including the single unpaired T',
  len(first.primer) - first.anneal_nt, len(P.RT_HANDLE) + 1)
c('U_fwd defines the probe-A boundary of the copied preamp product', second.product().top()[:len(P.U_FWD)], P.U_FWD)
s=Source(sources_root()/H.parent.name/'s41592-022-01684-z_41592_2022_1684_MOESM3_ESM.xlsx.txt','Selected published original source; see native migration bounded record')
if have(c,s,label='Original source transcription'):
 compact=re.sub(r'\s+','',s.path.read_text())
 for name,seq in [('sourceprobeAfixedstart',P.PROBE_A_5_SITE+P.PROBE_A_UMI+P.PROBE_A_SPACER),('sourceprobeB3end',P.PROBE_B_SPACER+P.PROBE_B_POLYA+'/3AzideN/'),('sourceU_fwd',P.U_FWD),('sourceOligo_dTGT',''.join(part.top for part in P.DTGT_PARTS)),('sourceP5_family',P.P5_PREFIX+P.P5_INDEX+P.P5_ARM),('sourceP7_N701',P.P7_PREFIX+P.P7_INDEX+P.P7_ARM)]:c(name,seq in compact,True)
graph = P.protocol_graph()
c("the paired preamplification founder preserves the reporter identifiers",
  [claim.status for claim in check_graph(graph)
   if claim.target == "preamp_pcr" and claim.question == P.MolecularRelation.PCR_PRODUCT.value],
  [Status.CONDITIONAL])
hybrid = graph.materials['hybrid']
joined = graph.materials['joined']
retained = graph.materials['preamp_aliquot']
c('Ligation uses the annealed connector preparation and its carried reagents',
  (graph.steps['ligate'].geometry.scenes[0] is hybrid.state,
   [port.material for port in graph.steps['ligate'].inputs]),
  (True, ['hybrid', 'hybrid_connector', 'hybrid_ligase']))
c('The intact reporter in the lysate consists of the two joined probes',
  (tuple(retained.chemical_state), retained.state is joined.state),
  ((*hybrid.state.strands['A'].segs, *hybrid.state.strands['B'].segs), True))
c.report()
