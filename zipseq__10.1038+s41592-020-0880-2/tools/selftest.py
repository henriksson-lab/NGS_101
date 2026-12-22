#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
from storage import data_root
import zipseq as P
from checks import Check
c=Check();c.section("ZipSeq source transcription");c("zipcode 1",P.ZIP1,"GTAGCAACCACAGATCGCACCCGAGAATTCCATGATGC"+"A"*28);
from checks import Source, have
import re
source=Source(data_root() / 'sources/cite-seq__10.1038+nmeth.4380/nmeth.4380_supp_NIHMS891423-supplement-3.pdf.txt',
              "Original CITE-seq supplemental protocol, 2017-07-03, p.6; fetch via tools/get_sources.py cite-seq")
if have(c,source,label="ZipSeq cited predecessor RPI transcription"):
    source_text=re.sub(r"\s+", "", source.path.read_text())
    c("RPI1 checked against independently extracted original protocol", P.CITE_RPI1 in source_text, True)
graph = P.protocol_graph()
recovery = graph.steps["gem_phase_recovery"]
silane = graph.steps["gem_silane_cleanup"]
amplification = graph.steps["cdna_pcr"]
c("SILANE recovery takes the separated aqueous GEM-RT phase",
  silane.inputs[0].material, recovery.outputs[0])
c("cDNA amplification takes the mixed SILANE eluate",
  amplification.inputs[0].material, silane.outputs[0])
plan = graph.sequencing["loaded_rna_component"]
c("The transcript library handed to the pool is the one drawn at readout",
  tuple(graph.materials["sequencing_pool"].state.strands["rna"].segs), tuple(plan.library.segments))
c("All three v3 contacts land on the double-stranded product",
  [p.role for p in plan.primers if P.sp.locate(plan.library, p)], list(plan.acquired_roles))
c("The fragment's ligated end retains the 32-base input arm before indexing",
  graph.materials["rna_lig_cleanup_out"].state.strands["adapted"].segs[-1].top,
  P.INDEX1_PRIMER[len(P.STEM_COMPLEMENT):-1])
c("Reciprocal indexing supplies the full source-defined Read 2 interval",
  "A" + P.INDEX1_PRIMER in plan.library.top(), True)
zipcode = graph.sequencing["loaded_zip_component"].library
c("The pool continues to contain individual zipcode molecules",
  tuple(graph.materials["sequencing_pool"].state.strands["zip"].segs), tuple(zipcode.segments))
c("The displayed zipcode keeps both production ends",
  (zipcode.top().startswith(P.ZIP_FORWARD.top()),
   zipcode.top().endswith(P.revcomp(P.ZIP_REVERSE.top()))), (True, True))
c("The retained zipcode contains the eight spatial bases",
  [segment.top for segment in zipcode if segment.feature == P.REGION], [P.revcomp(P.ZIPCODE1)])
guide = Source(data_root() / "sources" / H.parent.name / "ZipSeq_Library_Construction_RevB.pdf.txt",
               "Hu's corrected author-lab ZipSeq guide, Oligo Parts List")
if have(c, guide, label="corrected guide oligo orders"):
    text = re.sub(r"\s+", "", guide.path.read_text())
    c("Corrected guide prints the additive, SI-PCR and six-variable RPI",
      tuple(primer.top() in text for primer in (P.ZIP_ADDITIVE, P.ZIP_FORWARD, P.ZIP_REVERSE)),
      (True, True, True))
c.report()
