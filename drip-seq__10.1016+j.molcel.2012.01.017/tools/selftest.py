#!/usr/bin/env python3
"""Check the read-supported DRIP library candidate and page."""
from pathlib import Path
import sys
H = Path(__file__).resolve().parent
sys.path[:0] = [str(H), str(H.parents[1] / "lib")]
import chem
from build_page import render
from checks import Check

check = Check()
graph = chem.protocol_graph()
plan = graph.sequencing["sequencing_library"]
check("Candidate left arm includes the legacy PE P5 and Read 1 intervals",
      plan.library.top().startswith(chem.TRUSEQ_P5_FULL), True)
check("Candidate right arm preserves the observed read-through prefix",
      plan.library.top().endswith("ACTGTG" + chem.READ_THROUGH_FINISHED + chem.P7_RC), True)
check("Read 1 meets the observed six-base DRIP barcode first",
      chem.sp.locate(plan.library, plan.primers[0]).reads_from, "NT2 DRIP barcode")
check("Terminal acquisition keeps the deposit spans distinct",
      tuple(layout.reads for layout in plan.deposited_reads), ((("Read 1", 41),), (("Read 1", 58),)))
check("The candidate library renders in the open sequencing readout",
      chem.FINAL_CAPTION in render(), True)
check.report()
