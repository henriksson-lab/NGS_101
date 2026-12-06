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
c("GEX ligation checks both cohesive 3′ ends",
  [(end.owner, end.polarity) for scene in ligation.geometry.scenes
   for end in scene.ligation_ends],
  [("adapter", "3-prime"), ("substrate", "3-prime")])
c("GEX indexing uses the drawn ligated precursor",
  g.steps["rna_pcr"].geometry.template is g.materials["rna_adapted"].state)
c("ADT amplification retains the precursor and primer identifier annotations",
  [claim.status for claim in check_graph(g)
   if claim.target == "adt_pcr" and claim.question == M.MolecularRelation.PCR_PRODUCT.value],
  [Status.CONDITIONAL])
c.report()
