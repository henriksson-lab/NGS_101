#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from checks import Check
from seqprimers import locate

check = Check()
graph = chem.protocol_graph()
plan = graph.sequencing["library"]
retained = graph.materials["page_library"].state
expected_suffix = chem.READ_THROUGH_ARM + chem.RUN_INDEXES["SRR3361017"] + chem.P7_RC
check("The sequenced P7-side interval matches the selected PAGE product",
      (plan.library.top().endswith(expected_suffix),
       "".join(part.top for part in retained.strands["top"].segs).endswith(expected_suffix)),
      (True, True))
hit = locate(plan.library, plan.primers[0])
check("The candidate Read 1 contact leads into the inline barcode",
      (hit.strand, hit.reads_from), ("bottom", "5-prime random barcode"))
check.report()
