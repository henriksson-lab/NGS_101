#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1] / "lib")]
from checks import Check
from chem import (ADAPTER_WRITTEN, HICAR7_I0_WRITTEN, I501_WRITTEN, I7_10_L_WRITTEN,
                  ME_REV_WRITTEN, TRUSEQ_R1_SPLINT)

c = Check()
c.section("HiCAR published 2022 Table S1 transcription (mmc2.xlsx)")
c("BfaI-truseqR1-pmeI-nextera7", ADAPTER_WRITTEN,
  "/5Phos/TAAGATCGGAAGAGCGTCGTGTttaaaCGGAGATGTGTATAAGAGACAG")
c("Tn5MErev", ME_REV_WRITTEN, "/5Phos/CTGTCTCTTATACACATCT")
c("TruseqR1 splint", TRUSEQ_R1_SPLINT, "ACACGACGCTCTTCCGATCT")
c("NEB primer i501", I501_WRITTEN,
  "AATGATACGGCGACCACCGAGATCTACACTATAGCCTACACTCTTTCCCTACACGACGCTCTTCCGATCT")
c("Nextera-pcr-i7-10-L", I7_10_L_WRITTEN,
  "CAAGCAGAAGACGGCATACGAGATCAGCCTCGGTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG")
c.section("Later 2023 protocol (version history only)")
c("HiCAR7-i0 ordering string", HICAR7_I0_WRITTEN,
  "/5Phos/taGGTCTGAGTTCGCACAAAGGGAAGAGCGTCGTGTGGAGATGTGTATAAGAGACAG")
c.report()
