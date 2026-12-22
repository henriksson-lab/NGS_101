#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import snmc_seq2 as M
from build_page import render
from checks import Check
from presentation_audit import sequencing_end_problems
c=Check(); c.section("source transcription")
c("representative P5L_AD002 inline barcode",M.INLINE,"CGATGT")
c("Supplementary Table 2 P5 pair 1",M.P5_INDEX_1,
  "AATGATACGGCGACCACCGAGATCTACACACGATCAGACACTCTTTCCCTACACGACGCTCT")
c("Supplementary Table 2 P7 pair 1",M.P7_INDEX_1,
  "CAAGCAGAAGACGGCATACGAGATAGGCAATGGTGACTGGAGTTCAGACGTGTGCTCTT")
c("Table2 P5 index code10bp",M.P5_INDEX_1_CODE,"ACGATCAGAC")
c("Table2 P7 index code10bp",M.P7_INDEX_1_CODE,"CATTGCCTAT")
c("The open sequencing pool supports both printed readout ends",
  sequencing_end_problems(render()), [])
c.report()
