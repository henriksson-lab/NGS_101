#!/usr/bin/env python3
from pathlib import Path
import sys,re
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
import matq_seq as P
from checks import Check,Source,have
from storage import sources_root
c=Check();g=P.protocol_graph()
src=Source(sources_root()/HERE.parent.name/'nmeth.4145_41592_2017_BFnmeth4145_MOESM227_ESM.pdf.txt','published complete MATQ protocol')
if have(c,src,label='published MATQ oligos'):
 text=re.sub(r'\s+','',src.path.read_text())
 for label,seq in (('GAT27dT',P.GAT27_DT),('GAT27-5N3G',P.GAT27_5N3G),('GAT27-5N3T',P.GAT27_5N3T),('GAT21-6N3G',P.GAT21_6N3G),('GAT27',P.GAT27),('3NGAT24',P.THREE_N_GAT24)):
  c(label+' source transcription',seq in text,True)
for step,template in (('wta','duplex'),('conversion','wta_clean'),('library_pcr','cleaned_ligation')):
 c(step+' uses its actual precursor',g.steps[step].geometry.template is g.materials[template].state,True)
first_copy = g.steps["copy_gat27"].geometry
second_copy = g.steps["copy_gat21"].geometry
c("successive WTA footprints use the same primer", (first_copy.primer, second_copy.primer),
  (P.GAT27_PRIMER, P.GAT27_PRIMER))
c("WTA landings pair 27 bases then the copied 21-base handle",
  (first_copy.anneal_nt, second_copy.anneal_nt), (27, 21))
c("second-strand UMI persists in the WTA reference",
  [(s.feature.id, len(s.top)) for s in g.materials["wta_product"].state if s.feature],
  [("matq_amplicon_umi", 6)])
conversion = g.steps["conversion"].geometry
c("conversion roles share one pool with unassigned member identity",
  (conversion.symmetric_species,
   tuple(g.producer_of(p.material).inputs[0].material
         for p in g.steps["conversion"].inputs[1:3])),
  (False, ("gat24_primer", "gat24_primer")))
c("conversion windows reserve the degenerate 5′ bases at both ends",
  [(hit.end - hit.start, hit.free5) for hit in (conversion.forward_hit, conversion.reverse_hit)],
  [(24, 3), (24, 3)])
plan = g.sequencing["sequencing_pool"]
c("the pooled library carries both documented shared TruSeq terminal regions",
  (plan.library.top().startswith(P.SHARED_P5), plan.library.top().endswith(P.il.P7_RC)),
  (True, True))
c("both inferred read contacts enter the same sheared MATQ fragment",
  [(hit.strand, hit.reads_from) for hit in
   (P.sp.locate(plan.library, primer) for primer in plan.primers)],
  [("bottom", "sheared MATQ cDNA"), ("top", "sheared MATQ cDNA")])
c("the quantification aliquot is separate from the retained pooling input",
  (g.steps["allocate_quantification"].outputs,
   g.steps["pool_libraries"].inputs[0].material),
  (("quantification_aliquot", "library_for_pool"), "library_for_pool"))
c.report()
