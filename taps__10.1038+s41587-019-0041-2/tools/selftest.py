#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import taps
from checks import Check
c=Check(); c.section("source transcription"); c("TruSeq Index 6", taps.INDEX6, "GCCAAT")
import illumina as il
# NEB E7335 manual v8.0_6/24, Set 1 table: printed Index 1 and Index 12 primers (-s- dropped).
c("E7335 Index 1 primer", il.P7 + taps.E7335_SET1_WINDOWS[1] + il.TRUSEQ_READ2,
  "CAAGCAGAAGACGGCATACGAGATCGTGATGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT")
c("E7335 Index 12 primer", il.P7 + taps.E7335_SET1_WINDOWS[12] + il.TRUSEQ_READ2,
  "CAAGCAGAAGACGGCATACGAGATTACAAGGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT")
c.report()
