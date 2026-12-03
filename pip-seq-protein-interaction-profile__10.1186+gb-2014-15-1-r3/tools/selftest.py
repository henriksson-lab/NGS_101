#!/usr/bin/env python3
# Construction checks run in chem.protocol_graph(); this suite only confirms it is publishable.
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
from checks import Check
import chem
c = Check()
c("finished graph is publishable", chem.protocol_graph().publishable, True)
# Illumina 1000000002694, Oligonucleotide Sequences for the Small RNA v1 and v1.5 Kits.
c("v1.5 RT/PCR primer 1", chem.V15_RT_PRIMER, "CAAGCAGAAGACGGCATACGA")
c("v1.5 PCR primer 2", chem.V15_FORWARD, "AATGATACGGCGACCACCGACAGGTTCAGAGTTCTACAGTCCGA")
c.report()
