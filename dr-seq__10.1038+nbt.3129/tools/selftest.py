#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem as P
from checks import Check,Source,have
from storage import sources_root
c=Check();graph=P.protocol_graph()
src=Source(sources_root()/H.parent.name/"nbt.3129_PMC4374170.xml.txt","published original Methods P1/P2/biotinP3")
if have(c,src,label="DR-seq original primer transcription"):
 text="".join(src.path.read_text().split())
 for name,seq in (("P1",P.P1),("P2",P.P2),("biotin-P3",P.P3)):
  c("original "+name,seq in text,True)
plan = graph.sequencing["rna_library"]
c("the first RNA mate lands on the barcode, the second on the opposite Ad-2 end",
  tuple(P.sp.locate(plan.library, p).reads_from for p in plan.primers),
  ("cell barcode", "Ad-2 common handle complement"))
c("both delegated bead cleanups retain the RNA PCR product without replacing the ends",
  graph.materials["rna_library"].state, graph.materials["rna_library_amplicon"].state)
genome = graph.sequencing["dna_library"]
c("genome recovery retains both PCR-derived ends",
  graph.materials["dna_library"].state, graph.materials["dna_genome_amplicon"].state)
c("both modeled flow-cell sequences are supplied by the PCR stocks",
  (genome.library.top().startswith(P.il.NEBNEXT_UNIVERSAL_PRIMER),
   genome.library.top().endswith(P.il.P7_RC)), (True, True))
c("genome mates have opposing contacts within the same recovered duplex",
  tuple(P.sp.locate(genome.library, p).strand for p in genome.primers[:2]),
  ("bottom", "top"))
c("the example index is a candidate for acquisition",
  genome.unassigned_roles, ("Index 1 (i7)",))
c.report()
