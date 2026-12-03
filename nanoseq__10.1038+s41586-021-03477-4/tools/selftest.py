#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent
sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
from checks import Check
import nanoseq_chem as M
c=Check()
c.section("NanoSeq published Methods qPCR oligos")
c("NanoPCR1", "".join(x.top for x in M.NANOQPCR1), "ACACTCTTTCCCTACACGAC")
c("NanoPCR2, version of record", "".join(x.top for x in M.NANOQPCR2), "GTGACTGGAGTTCAGACGTGTG")
c.report()
