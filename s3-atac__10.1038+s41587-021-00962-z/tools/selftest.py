#!/usr/bin/env python3
"""Source-transcription checks for the s3-ATAC protocol-specific oligos."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import s3atac as S
from build_page import render
from checks import Check

check = Check()
check.section("Supplementary Tables 2--5 transcription")
check("SBS12_18_UME_sci_1", "".join(s.top for s in S.tn5_transfer()),
      "CGTGTGCTCTTCCGATCTGAACCGCGUAGATGTGTATAAGAGACAG")
check("PCR_i7_P7.S701", "".join(s.top for s in S.i7_pcr_primer()),
      "CAAGCAGAAGACGGCATACGAGATTCGCCTTAGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT")
check("PCR_A_i5_A", "".join(s.top for s in S.i5_pcr_primer()),
      "AATGATACGGCGACCACCGAGATCTACACCCTTAAGATCGTCGGCAGCGTC")
graph = S.protocol_graph()
copied = graph.materials["i5_first_copy"].chemical_state
check("Q5U installs A opposite original uracil",
      next(part.top for part in copied if part.name == "base copied opposite dU"), "A")
check("i7 PCR consumes the i5-first-copy duplex",
      graph.steps["library_pcr"].inputs[0].material, "i5_first_copy")
page = render()
readout = page.split('<section id="sequencing-readout"', 1)[1].split('<details>', 1)[0]
check("The open final duplex locates each barcode beneath the molecule",
      [label for label in ("^ i5", "^ Tn5 barcode, read orientation", "^ i7, read orientation")
       if f">{label}</tspan>" in readout],
      ["^ i5", "^ Tn5 barcode, read orientation", "^ i7, read orientation"])
check("The visible readout shows all four directions on one library figure",
      (readout.count('class="chem-process-label"'), readout.count('<figure')), (4, 1))
check("The primer detail table does not repeat the readout diagram",
      page.count(">^ Tn5 barcode, read orientation</tspan>"), 1)
check.report()
