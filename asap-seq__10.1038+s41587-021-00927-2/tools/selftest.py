#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import asap_seq as M
from checks import Check, Source, have
from storage import sources_root

c = Check()
guide = Source(
    sources_root() / H.parent.name /
    "CG000209_Chromium_NextGEM_SingleCell_ATAC_ReagentKits_v1.1_UserGuide_RevD.pdf.txt",
    "study-cited 10x CG000209 Rev D, Appendix pp. 49–50",
)
if have(c, guide, label="cited 10x Rev D appendix"):
    appendix = guide.path.read_text().split("Protocol Step 1 – Transposition")[-1]
    bead = "-".join(part.top for part in M.bead_primer())
    c("the cited Rev D appendix prints the represented PN-2000210 oligo", bead in appendix, True)
    c("the cited Rev D appendix prints the represented sample-index primer",
      f"{M.il.P7}-{'N' * 8}-{M.SI_REVERSE_ARM}" in appendix, True)
c("two separately sequenced modalities", len(M.FINAL_LIBRARIES), 2)
graph = M.protocol_graph()
copy = graph.materials["adt_first_copy"]
c("ADT indexing consumes the checked RPI-x-initiated strand",
  graph.steps["adt_pcr"].inputs[0].material, copy.id)
c("first copy retains the tag identifiers and installs the sample index",
  {part.feature for part in copy.chemical_state if part.feature},
  {M.CELL, M.UBI, M.ANTIBODY, M.ADT_I7})
c.report()
