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
    compact = re.sub(r'\s+', '', s.path.read_text())
    for label, sequence in (
        ('probe A fixed start', P.PROBE_A_5_SITE + P.PROBE_A_UMI + P.PROBE_A_SPACER),
        ('probe B 3′ end', P.PROBE_B_SPACER + P.PROBE_B_POLYA + '/3AzideN/'),
        ('U_fwd', P.U_FWD), ('Oligo_dTGT', ''.join(part.top for part in P.DTGT_PARTS)),
        ('SmartPLA P5 family', P.P5_PREFIX + P.P5_INDEX + P.P5_ARM),
        ('SmartPLA P7 N701', P.P7_PREFIX + P.P7_INDEX + P.P7_ARM),
    ):
        c(label + ' matches the original', sequence in compact)
    for label, sequence in [('SmartPLA_Read1', P.P5_ARM), ('SmartPLA_i7Read', P.I7_READ_PRIMER),
                            ('SmartPLA_i5Read', P.I5_READ_PRIMER)]:
        c(label + ' matches Supplementary Table 8', label + sequence in compact)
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
plan = graph.sequencing['library']
c('the paired sequencing reference preserves the indexing product',
  plan.library is graph.materials['indexed'].chemical_state)
c('the representative read carries the constrained UMI and both protein barcode spans',
  [(entry.feature.id, entry.cycle_start, entry.cycle_end)
   for entry in P.sp.feature_spans(plan.library, plan.primers, plan.read_lengths)
   if entry.read == 'Read 1'],
  [(P.PLA_UMI.id, 2, 17), (P.BARCODE_A.id, 22, 29), (P.BARCODE_B.id, 65, 72)])
c('the i5 index remains a symbolic feature rather than a fixed eight-base segment',
  [(part.is_role_token(), part.length_bp) for part in plan.library if part.feature == P.I5],
  [(True, None)])
c.report()
