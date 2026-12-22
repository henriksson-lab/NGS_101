"""Canonical PacBio SMRTbell sequences.

The standard SMRTbell hairpin is widely published (Travers et al. 2010, Nucleic Acids Res.
38:e159, and PacBio template-preparation guides). Under the 2026-12-20 standard-chemistry
rule (AGENTS.md), protocols whose own sources leave the hairpin unprinted may draw it from
here, marked inferred, with the study's kit named.

The sequence is written in the direction met while traversing a closed SMRTbell: top insert
strand, then this hairpin, then the reverse-complement insert. In that orientation the
blunt-ligated 45-base cap and the A/T-overhang cap (insert dA, 44-base cap with a 3' dT)
give the same closed sequence: the blunt cap's terminal A and T are the insert dA and the
adapter dT of the A/T route.
"""
from chemdraw import revcomp

SMRTBELL_HAIRPIN = "ATCTCTCTCTTTTCCTCCTCCTCCGTTGTTGTTGTTGAGAGAGAT"   # 45 nt, closed orientation
SMRTBELL_STEM = 9                                                 # ATCTCTCTC / GAGAGAGAT
SMRTBELL_LOOP = SMRTBELL_HAIRPIN[SMRTBELL_STEM:-SMRTBELL_STEM]    # 27 nt
# Body of the A/T-overhang cap between the insert dA and the adapter dT.
SMRTBELL_OVERHANG_BODY = SMRTBELL_HAIRPIN[1:-1]                   # 43 nt, 8-base stem
SEQUENCING_PRIMER_FOOTPRINT = "AACGGAGGAGGAGGA"                   # 3' contact of the C2/v4 primers

if SMRTBELL_HAIRPIN[:SMRTBELL_STEM] != revcomp(SMRTBELL_HAIRPIN[-SMRTBELL_STEM:]):
    raise AssertionError("SMRTbell hairpin stem must self-pair")
if SMRTBELL_LOOP.count(revcomp(SEQUENCING_PRIMER_FOOTPRINT)) != 1:
    raise AssertionError("the sequencing-primer footprint must pair once within the loop")
