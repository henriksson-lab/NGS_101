#!/usr/bin/env python3
"""Source-transcription checks for Seq-Well oligos."""
from __future__ import annotations
import sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE)); sys.path.insert(0,str(HERE.parents[1]/"lib"))
import seq_well as S
from build_page import render
from presentation_audit import measure, sequencing_end_problems
from checks import Check
c=Check(); c.section("2017 Supplementary Table 1 transcription")
c("barcoded bead template",S.BEAD_TEMPLATE,"TTTTTTTAAGCAGTGGTATCAACGCAGAGTACJJJJJJJJJJJJNNNNNNNNTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT")
c("template-switching oligo bases",S.TSO,"AAGCAGTGGTATCAACGCAGAGTGAATGGG")
c("SMART PCR primer",S.SMART_PCR,"AAGCAGTGGTATCAACGCAGAGT")
c("P5-SMART hybrid bases",S.P5_HYBRID,"AATGATACGGCGACCACCGAGATCTACACGCCTGTCCGCGGAAGCAGTGGTATCAACGCAGAGTAC")
c("custom Read 1 primer",S.CUSTOM_R1,"GCCTGTCCGCGGAAGCAGTGGTATCAACGCAGAGTAC")
graph = S.protocol_graph()
c("first SMART copy consumes the washed beads retained after counting",
  graph.steps["smart_first"].inputs[0].material, "beads_for_wta")
c("second SMART copy uses the newly synthesized opposite strand",
  graph.steps["smart_second"].inputs[0].material, "smart_first_product")
c("amplification starts from the representative paired product",
  graph.steps["preamp"].inputs[0].material, "smart_second_product")
c("Tagmentation uses the selected WTA aliquot rather than the whole retained pool",
  graph.steps["tagment"].inputs[0].material, "tagmentation_aliquot")
markup = render()
c("the open production route reaches the NextSeq loading stock",
  measure(markup)["visible_workflow_routes"][-1]["end"], "nextseq_library")
c("the loading stock carries both ends shown in the open sequencing readout",
  sequencing_end_problems(markup), [])
c.report()
