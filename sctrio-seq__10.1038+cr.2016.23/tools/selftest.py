#!/usr/bin/env python3
"""Source-transcription checks for scTrio-seq."""
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem as P
from build_page import render_page
from checks import Check
from presentation_audit import sequencing_end_problems
c = Check()
graph = P.protocol_graph()
c("transcript and joint DNA output libraries", len(graph.sequencing), 2)
closed, opened, first, second = P._rna_e7370_reference()
c("RNA Index 23 and universal copies have the expected contacts", (first.anneal_nt, second.anneal_nt), (32, 33))
c("RNA universal copy receives the indexed daughter", second.template.top(), first.product().top())
c("Compatible cDNA hairpin closes at the adapter and fragment overhangs",
  (closed.adapter_overhang, closed.insert_overhang), ("T", "A"))
c("Both compatible adapter loops open at dU",
  (opened.left.removed_base, opened.right.removed_base), ("U", "U"))
rna = graph.sequencing["rna_loaded_library"]
c("Compatible RNA product has both fixed distal ends and the selected index interval",
  (rna.library.top().startswith(P.il.NEBNEXT_UNIVERSAL_PRIMER),
   rna.library.top().endswith(P.RRBS_R2_SITE + P.RNA_INDEX + P.RNA_INDEX_FLANK + P.il.P7_RC)),
  (True, True))
c("Recovered and loaded RNA carry the same indexed library as the PCR product",
  all(graph.materials[key].state is rna.library for key in ("rna_indexed_product", "rna_library", "rna_loaded_library")), True)
c("Both source-supported sequenced ends have an open production route",
  sequencing_end_problems(render_page()), [])
dna = graph.sequencing["dna_loaded_library"]
c("The same selected DNA duplex reaches both PCR products and sequencing",
  all(graph.materials[key].chemical_state is dna.library for key in ("dna_round1", "dna_round2"))
  and graph.materials["dna_loaded_library"].state is dna.library, True)
converted = graph.materials["recovered"].state.strands["selected nuclear strand"].segs
c("Exemplar MspI flanks have U in converted DNA and T in the copied DNA",
  ([part.top for part in converted if "filled MspI site" in part.name],
   [part.top for part in dna.library if "filled MspI site" in part.name]),
  (["UGG", "UUG"], ["TGG", "TTG"]))
c("Both full RRBS read primer sites face inward on the sampled library model",
  tuple((site.strand, site.free5) for site in
        (P.sp.locate(dna.library, primer) for primer in dna.primers)),
  (("bottom", 0), ("top", 0)))
c("The reconstructed P5/P7 arms surround the sample-specific RRBS index",
  (dna.library.top().startswith(P.il.TRUSEQ_P5_FULL),
   dna.library.top().endswith(P.RRBS_R2_SITE + P.RRBS_INDEX + P.il.P7_RC)), (True, True))
c("Both compatible RNA sequencing-primer sites face inward",
  tuple((site.strand, site.free5) for site in
        (P.sp.locate(rna.library, primer) for primer in rna.primers)),
  (("bottom", 0), ("top", 0)))
c.report()
