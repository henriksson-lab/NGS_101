#!/usr/bin/env python3
"""Source-transcription checks for scDam&T-seq."""
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem as P
from build_page import render
from checks import Check
from presentation_audit import sequencing_end_problems
c=Check()
c("printed DamID top example", P.DAM_TOP,
  "GGTGATCCGGTAATACGACTCACTATAGGGGTTCAGAGTTCTACAGTCCGACGATCNNNTGCANNNTATGGA")
c("printed DamID bottom example", P.DAM_BOTTOM,
  "TCCATANNNTGCANNNGATCGTCGGACTGTAGAACTCTGAACCCCTATAGTGAGTCGTATTACCGGGAGCTT")
c("printed CEL-seq2 example", P.CEL_PRIMER,
  "GCCGGTAATACGACTCACTATAGGGAGTTCTACAGTCCGACGATCNNNGATGNNNTCAT" + "T" * 25 + "V")
c("printed RPi CGTGAT example", P.RNA_PCR_INDEX,
  "CAAGCAGAAGACGGCATACGAGATCGTGATGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA")
c("printed RP1", P.RNA_PCR1,
  "AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGA")
graph = P.protocol_graph().require_publishable()
retained = graph.materials['final_cleanup_2_kept'].state
for key, label in (('rna_library', 'Transcript'), ('damid_library', 'DamID')):
    c(f"{label} readout class refers to the same recovered mixture",
      graph.materials[key].state is retained, True)
    library = graph.sequencing[key].library
    c(f"{label} indexed construct survives both bead cleanups",
      any(tuple(strand.segs) == tuple(library.segments) for strand in retained.strands.values()), True)
markup = render()
c("The retained mixture is displayed before the two readouts",
  markup.index('Retained molecular route') < markup.index('id="sequencing-readout"'), True)
c("The visible production route supports the two mixed-library readouts",
  sequencing_end_problems(markup), [])
c.report()
