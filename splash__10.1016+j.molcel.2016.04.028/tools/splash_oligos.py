"""Published SPLASH adapter and RT-primer oligos."""
from chemdraw import Segment, feature, oligo
import illumina as il


RNA_LINKER = "CTGTAGGCACCATCAAT"
RT_LEFT = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGC"
RT_MIDDLE = "CACTCA"
RT_RIGHT = "TTCAGACGTGTGCTCTTCCGATCTATTGATGGTGCCTACAG"
UNIVERSAL_PCR_PRIMER = il.NEBNEXT_UNIVERSAL_PRIMER
REFERENCE_INDEX = "CGTGAT"
REFERENCE_INDEX_FEATURE = feature(
    "splash_set1_index1_reference", "sample_index", "fixed",
    note="NEB E7335S/L Index 1 reference; the study member is unresolved")
INDEX1_PCR_PRIMER = il.P7 + REFERENCE_INDEX + il.TRUSEQ_READ2


def oligos():
    return (
        oligo("3-prime RNA adapter", [Segment("3-prime adapter", RNA_LINKER)],
              five="5′-/5rApp/-", three="-/3ddC/-3′"),
        oligo("96-nt RT primer (5′P in 2016 Figure S2F)", [
            Segment("RT primer 5-prime arm", RT_LEFT),
            Segment("internal spacer 1", "[iSp18]", placeholder=True),
            Segment("central tract", RT_MIDDLE),
            Segment("internal spacer 2", "[iSp18]", placeholder=True),
            Segment("adapter-binding 3-prime arm", RT_RIGHT),
        ], five="5′-/5Phos/-"),
        oligo("NEB E7335L v3.1 Universal PCR Primer", [
            Segment("universal PCR primer", UNIVERSAL_PCR_PRIMER[:-1]),
        ], three="-s-T-3′"),
        oligo("NEB E7335L v3.1 Index 1 PCR Primer", [
            Segment("P7", il.P7, "p7"),
            Segment("Index 1 reference", REFERENCE_INDEX, "cbc", feature=REFERENCE_INDEX_FEATURE),
            Segment("Read 2 arm before terminal T", il.TRUSEQ_READ2[:-1], "r2"),
        ], three="-s-T-3′"),
    )
