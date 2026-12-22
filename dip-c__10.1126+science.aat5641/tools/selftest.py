#!/usr/bin/env python3
"""Check the representative original Dip-C META route."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

from checks import Check, run_common
from chemdraw import revcomp
import dipc as M
import illumina as il
import seqprimers as sp

c = Check()
c.section("Dip-C protocol choices")
c("Drawn enzyme", M.WORKFLOW.enzyme.name, "MboI")
c("No biotin", M.WORKFLOW.marking, "none")
c("Amplification", M.WORKFLOW.amplification, "META")
c("META sequence before genomic read", M.META_READ_PREFIX_NT, 39)
graph = M.protocol_graph()
c("The sorted cell has the actual ligated precursor",
  graph.steps["isolate"].inputs[0].material, "contacts")
c("Exonuclease I separates the first two pairs of PCR stages",
  [graph.steps[f"meta_pcr_{stage}"].inputs[0].material for stage in (2, 3)],
  ["meta_pcr_1_retained", "meta_pcr_2_retained"])
c("The same Q5 supply continues from the first extension into PCR",
  graph.steps["meta_pcr_1"].inputs[3].material, "meta_pcr_1_carried_q5")
plan = graph.sequencing["library"]
top = plan.library.top().upper()
c("P5 and P7 originate from the universal and indexed primers",
  (top.startswith(il.NEBNEXT_UNIVERSAL_PRIMER), top.endswith(il.P7_RC)), (True, True))
c("Both sequencing-primer entry sites precede their original META tag and mosaic end",
  tuple(sp.locate(plan.library, primer).strand for primer in plan.primers),
  ("bottom", "top"))
c("Both original tag orders remain present with their transferred mosaic ends",
  (M.META_TAG_1 + M.META_MOSAIC_END in top, revcomp(M.META_TAG_2 + M.META_MOSAIC_END) in top),
  (True, True))
c("The library enters the readout from the selected size fraction",
  graph.steps["allocate_qpcr"].inputs[0].material, "size_select_kept")
c("Original paired acquisition", tuple(plan.read_lengths.values()), (250, 250))
run_common(c)
c.report()
