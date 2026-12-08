#!/usr/bin/env python3
"""Source-boundary checks for the txci-ATAC model."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import txci_atac as T
from checks import Check, Source, have
from storage import sources_root

c = Check()
c.section("txci-ATAC source boundaries")
c("Tn5ME-A source sequence", "".join(s.top for s in T.tn5_a()),
  "TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG")
c("Tn5ME-B source sequence", "".join(s.top for s in T.tn5_b()),
  "CGTGTGCTCTTCCGATCTGAACCGCGAGATGTGTATAAGAGACAG")
c("Short SBS source sequence", T.SHORT_SBS, "CGTGTGCTCTTCCGATCT")
c("P7.S701 source sequence", "".join(s.top for s in T.p7_primer()),
  "CAAGCAGAAGACGGCATACGAGATTCGCCTTAGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT")
guide_name = "CG000209_Chromium_NextGEM_SingleCell_ATAC_ReagentKits_v1.1_UserGuide_RevD.pdf.txt"
guide_path = sources_root() / HERE.parent.name / guide_name
if not guide_path.is_file():
    guide_path = sources_root() / "asap-seq__10.1038+s41587-021-00927-2" / guide_name
guide = Source(guide_path, T.GEL_BEAD_SOURCE)
if have(c, guide, label="Cited CG000209 Rev D"):
    guide_text = guide.path.read_text()
    _, _, bead_section = guide_text.partition("Gel Bead Oligo")
    printed = "-".join(segment.top for segment in T.bead_oligo())
    c("Rev D gel-bead pattern matches the retained graph",
      printed in bead_section.partition("Linear Amplification")[0], True)
    _, _, index_section = guide_text.partition("Protocol Step 4.1 – Sample Index PCR")
    c("Rev D SI-PCR Primer B matches the retained graph",
      T.SI_PCR_FORWARD in index_section.partition("Sample Index PCR\nProduct")[0], True)
c.report()
