#!/usr/bin/env python3
"""Check read starts on the published primer-tail example."""
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
from checks import Check
import chem
import seqprimers as sp

check = Check()
plan = chem.protocol_graph().sequencing["sequencing_library"]
for primer, start in ((sp.NEXTERA["R1"], "plate barcode"),
                      (sp.NEXTERA["R2"], "V-segment primer site")):
    check(f"{primer.role} starts in the expected region", sp.locate(plan.library, primer).reads_from, start)
check.report()
