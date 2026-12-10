#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import dogma_seq as M
from checks import Check
from chemistry_validation import check_graph, Status
c = Check()
c("three separately sequenced modalities", len(M.FINAL_LIBRARIES), 3)
g = M.protocol_graph()
ligation = g.steps["rna_ligate"]
c("GEX ligation uses the adapter tip and both retained duplex overhangs",
  [(end.owner, end.polarity) for scene in ligation.geometry.scenes
   for end in scene.ligation_ends],
  [("adapter", "3-prime"), ("substrate", "3-prime"), ("substrate", "3-prime")])
gex_pcr = g.steps["rna_pcr"]
c("GEX indexing consumes the recovered post-ligation eluate",
  gex_pcr.inputs[0].material, "rna_postligation_eluate")
c("GEX indexing geometry uses the retained precursor",
  gex_pcr.geometry.template is g.materials["rna_postligation_eluate"].state)
c("ADT amplification retains the precursor and primer identifier annotations",
  [claim.status for claim in check_graph(g)
   if claim.target == "adt_pcr" and claim.question == M.MolecularRelation.PCR_PRODUCT.value],
  [Status.CONDITIONAL])
atac_plan = g.sequencing["atac_library"]
adt_plan = g.sequencing["adt_library"]
c("archive block lengths stay separate from library acquisition cycles",
  (atac_plan.deposited_reads[0].reads, atac_plan.read_lengths,
   adt_plan.deposited_reads[0].reads, adt_plan.read_lengths),
  ((("Block 1", 61), ("Block 2", 24), ("Block 3", 121)), {},
   (("Block 1", 28), ("Block 2", 30)), {}))
c.report()
