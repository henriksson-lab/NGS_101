#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import drop_bs as P
from build_page import render
from checks import Check
from presentation_audit import measure

c = Check()
c.section("Drop-BS source transcription")
c("N9 random primer", P.RANDOM_PRIMER, "TCGTCGGCAGCGTCAGATGTGTATAAGAGACAGNNNNNNNNN")
c("cell barcode length", P.CELL_LEN, 15)
c("converted ligation-arm complement matches Fig. S1 copy strand",
  P.CONVERTED_ARM_RC, "CTATCTCTTATACACATCTCCAAACCCACAAAAC")
c("converted bead PCR-site complement matches Fig. S1 copy strand",
  P.CONVERTED_PCR_SITE_RC, "ATCTCATATACCATCTTCTACTTA")
view = measure(render())
c("one open graphical library route without reaction settings",
  (view["visible_workflows"], view["visible_diagram_condition_text"]), (1, []))
c.report()
