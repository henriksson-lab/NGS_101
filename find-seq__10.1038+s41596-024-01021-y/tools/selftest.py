#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/'lib')]
from checks import Check,Source,have
from storage import sources_root
import chem as M
c=Check()
s=Source(sources_root()/H.parent.name/'s41596-024-01021-y_PMC11537836.xml.txt','Published original; see local ref/MANIFEST.md')
if have(c,s):
 text=''.join(s.path.read_text().split()).lower()
 c('Smart3 nativebiotin/riboTSO',('biotin-'+''.join(p.top for p in M.TSO[:-1])+'rGrGrG').lower() in text,True)
 c('native forwardPS',(M.FWD[:-3]+'A*T*G').lower() in text,True)
 c('matrix oligoT30V',('ACGAGCATCAGCAGCATACGAT30V').lower() in text,True)
graph = M.protocol_graph()
c('Both historical WTA recoveries feed the retained tagmentation input in order',
  tuple(tuple(step.id for step in graph.consumers_of(material)) for material in
        ('wta_cleanup_first_retained', 'wta_cleanup_retained', 'xt_qualified_wta')),
  (('wta_cleanup',), ('allocate_xt_qc',), ('xt_tagment',)))
for key in ("tso_library", "internal_library"):
 plan = graph.sequencing[key]
 c(key+' shows all four compatible primer contacts',
   M.sp.verify(plan.library, plan.primers, required_roles=plan.acquired_roles), [])
 c(key+' carries P5 and P7 from the indexed pool through cleanup',
   plan.library.top() in {''.join(s.top for s in strand.segs)
                          for strand in graph.materials['xt_indexed'].state.strands.values()}
   and plan.library.top().startswith(M.nx.P5) and plan.library.top().endswith(M.complement_segments((M.INDEX_REV.segments[0],))[0].top), True)
c('Only the template-switch fragment carries the eight-base transcript UMI',
  [sum(len(x.top) for x in graph.sequencing[key].library if x.feature == M.UMI)
   for key in ("tso_library", "internal_library")], [8, 0])
c('Observed 150-base mates do not assign index cycles',
  graph.sequencing['tso_library'].read_lengths, {"Read 1": 150, "Read 2": 150})
c.report()
