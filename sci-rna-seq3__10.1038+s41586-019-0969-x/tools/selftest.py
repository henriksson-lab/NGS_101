#!/usr/bin/env python3
"""Source-transcription checks for sci-RNA-seq3 oligos."""
from __future__ import annotations
import sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE)); sys.path.insert(0,str(HERE.parents[1]/"lib"))
import sci_rna_seq3 as S
from checks import Check
c=Check(); c.section("2019 Supplementary Table S11 transcription")
c("sc_ligation_RT_1",S.RT1,"CAGAGCNNNNNNNNTCCTACCAGTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT")
c("sc_ligation_1",S.HAIRPIN1,"GCTCTGACAATCAAGTUACGACGCTCTTCCGATCTACTTGATTGT")
c("P5-1",S.P5_1,"AATGATACGGCGACCACCGAGATCTACACCTCCATCGAGACACTCTTTCCCTACACGACGCTCTTCCGATCT")
c("P7-1",S.P7_1,"CAAGCAGAAGACGGCATACGAGATCCGAATCCGAGTCTCGTGGGCTCGG")
left, cut, right = S.user_cut_parts()
c("USER excises the named hairpin dU and leaves the UMI window intact",
  (cut.name, left[-1].name, right[0].name, next(part.top for part in right if part.name == 'UMI')),
  ('dU', 'ligation barcode', 'Read 1 handle', 'U' * 8))
graph = S.protocol_graph()
c("PCR geometry uses the product of the initial gap-fill hold",
  graph.steps['library_pcr'].geometry.template is graph.materials['gap_filled'].chemical_state)
c.report()
