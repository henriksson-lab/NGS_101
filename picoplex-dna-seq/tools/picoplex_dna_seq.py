"""PicoPLEX DNA-seq (Rubicon Genomics manual QAM-106-002) protocol declaration."""
from __future__ import annotations

from types import SimpleNamespace

from chemdraw import Construct, Scene, Segment, feature, iupac_complement, revcomp
import illumina as il
from pcr import PCRGeometry, PCRStrandContact, StrandPCRGeometry
from protocol_graph import (InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceDiscrepancy, StepKind, Terminal, Disposition)
from protocol_model import molecule, role
import seqprimers as sp


MANUAL = "PicoPLEX DNA-seq Instruction Manual QAM-106-002"
QRP_REPORT = "https://doi.org/10.1038/nmeth.4154"
QRP_RUN = "https://www.ebi.ac.uk/ena/browser/view/SRR4012089"
QRP_ORIGINAL_METADATA = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=2881664&retmode=xml"
RUBICON_QUICK_PROTOCOL = (
    "https://www.moldiag.in/wp-content/uploads/2016/06/"
    "QAM-111-002-PicoPLEX-DNA-seq-Kit-Quick-Protocol-final.pdf"
)
RUBICON_PLATE_MAP = "https://www.takara.co.kr/file/manual/pdf/Dual-Index-Plate-Map-FINAL.pdf"
QRP_DARK_CYCLES = 15
QRP_READ1_CYCLES = 50
QRP_INDEX_CYCLES = 10
PCR_PRIMER_EXCEPTIONS = {
    "index_pcr": (
        "QAM-106-002 Figures 4 and 7 identify the D501/D701 well-A1 pair, and its Library "
        "Quantification section supports the carried KAPA footprints. Rubicon does not print the "
        "indexing-primer orders; the product arms are drawn as inferred TruSeq HT sequence, but "
        "where each primer's 3′ end anneals within the preamplification common tail is not disclosed."
    ),
}

# Figure 4 (manual p. 7) and Figure 7 (Appendix 2, p. 17): rows A–H carry i5
# D501–D508, columns 1–6 carry i7 D701–D706; wells A7–H12 are blank.  The manual
# prints the 8-nt index strings below. Strand assignments in the reaction drawing
# follow the TruSeq CD convention and are marked inferred for this kit.
I5_INDEXES = {
    "D501": "TATAGCCT", "D502": "ATAGAGGC", "D503": "CCTATCCT", "D504": "GGCTCTGA",
    "D505": "AGGCGAAG", "D506": "TAATCTTA", "D507": "CAGGACGT", "D508": "GTACTGAC",
}
I7_INDEXES = {
    "D701": "ATTACTCG", "D702": "TCCGGAGA", "D703": "CGCTCATT",
    "D704": "GAGATTCC", "D705": "ATTCAGAA", "D706": "GAATTCGT",
}
# "Analysis of the Sequencing Reads" (p. 15): the first 11 cycles of each read
# contain quasi-random bases; the manual says to trim the initial 14 bases.
QUASI_RANDOM_CYCLES = 11
TRIM_BASES = 14

PICOPLEX_I5 = feature("picoplex_i5", "sample_index", "whitelist",
                      whitelist=f"{MANUAL} Figure 4/7 i5 D501–D508")
PICOPLEX_I7 = feature("picoplex_i7", "sample_index", "whitelist",
                      whitelist=f"{MANUAL} Figure 4/7 i7 D701–D706")
KAPA_P5, KAPA_P7 = il.KAPA_LIBRARY_QUANTIFICATION_PRIMERS
P5_FOOTPRINT = Segment("P5-side KAPA footprint", KAPA_P5, "p5", inferred=True)
P7_FOOTPRINT = Segment("P7-side KAPA footprint", revcomp(KAPA_P7), "p7", inferred=True)
assert il.P5.startswith(KAPA_P5) and revcomp(il.P7).endswith(revcomp(KAPA_P7))

# Bounded read check (2026-12-20): the first 8 MB of the ENA FASTQ of SRR4012089
# (GM12878.QRP, R300381, NextSeq single read, 15 dark cycles) gave 424,717 reads;
# 119 carry AGATCGGAAG.  In all of them the ten bases before the adapter's last
# preceding base are A/C (>=95% per position), the base next to the adapter is
# mixed, and the read-through continues as the TruSeq Read 2-side adapter
# (longest: AGATCGGAAGAGCACACG).  On the primer strand this is N followed by ten
# K (G/T) at the 3' end, i.e. the manual's 11 quasi-random cycles.  Data and the
# script live outside the repository ($CHEM_DATA/read_samples/picoplex_SRR4012089).
QRP_READ_SAMPLE = "ENA SRR4012089 FASTQ, bytes 0–8,000,000 (424,717 complete reads; 119 with AGATCGGAAG)"
QUASI_RANDOM_3PRIME = "N" + "K" * 10          # primer strand, 5'->3', read-backed (inferred)
OBSERVED_READ2_READTHROUGH = "AGATCGGAAGAGCACACG"
assert len(QUASI_RANDOM_3PRIME) == QUASI_RANDOM_CYCLES
assert revcomp(il.TRUSEQ_READ2).startswith(OBSERVED_READ2_READTHROUGH)
# The common tail ends ...CTCTTCCGATCT immediately 5' of the quasi-random bases
# (complement of the observed AGATCGGAAGAG read-through).  Its 5' bases are not
# printed by Rubicon and cannot be separated from the indexing-primer arm in the
# single-read deposit.
COMMON_TAIL_3PRIME = revcomp(OBSERVED_READ2_READTHROUGH[:12])


def quasi_random_segment(side: str) -> Segment:
    """Quasi-random primer contribution as drawn on the library top strand."""
    if side == "read1":
        top = QUASI_RANDOM_3PRIME
        name = "Read 1-side quasi-random bases (N + 10 K, inferred)"
    else:
        top = iupac_complement(QUASI_RANDOM_3PRIME)[::-1]
        name = "Read 2-side quasi-random bases (copied as 10 M + N, read-backed)"
    return Segment(name, top, placeholder=True, inferred=True, bottom=iupac_complement(top))


READ_LIMITATION = (
    "The recommended KAPA assay supports the two P5/P7 footprints on the retained product. "
    "The outer termini are drawn inferred at the first base of the P5 footprint and the last base "
    "of the P7 footprint, the termini of a standard P5/P7 library. Extra outer bases are not excluded. "
    "INFERRED — the TruSeq HT adapter arms follow the period Rubicon quick protocol’s TruSeq HT index "
    "identification; the Read 2-side arm start and the 11 quasi-random bases are supported by "
    "read-through in a bounded sample of the GM12878.QRP deposit. Rubicon does not print its "
    "indexing primers, so which arm bases come from the preamplification tail and which from the "
    "indexing primers is not established. The commercial guide does not prescribe a run’s acquired "
    "roles or lengths."
)
PICOPLEX_LIBRARY = Construct([
    P5_FOOTPRINT,
    Segment("TruSeq P5 arm to i5", il.P5[len(KAPA_P5):], "p5", inferred=True),
    role("i5 sample index", tag="cbc", length_bp=8, molecular_feature=PICOPLEX_I5),
    Segment("TruSeq Read 1 site", il.TRUSEQ_READ1, "r1", inferred=True),
    quasi_random_segment("read1"),
    role("Single-cell genomic insert"),
    quasi_random_segment("read2"),
    Segment("TruSeq Read 2-side adapter", revcomp(il.TRUSEQ_READ2), "r2", inferred=True),
    role("i7 sample index", tag="cbc", length_bp=8, molecular_feature=PICOPLEX_I7),
    Segment("i7 to P7 footprint arm", revcomp(il.P7)[:-len(KAPA_P7)], "p7", inferred=True),
    P7_FOOTPRINT,
], name="PicoPLEX DNA-seq dual-index library")


# Figure 4/7 identifies A1. Only the matching CD index convention and the
# separately supported KAPA footprints are assigned to this R300381 product.
A1_INDEX_SEGMENTS = {
    PICOPLEX_I5.id: Segment("D501 i5 sample index", I5_INDEXES["D501"], "cbc",
                           inferred=True, feature=PICOPLEX_I5),
    PICOPLEX_I7.id: Segment("D701 i7 sample index", I7_INDEXES["D701"], "cbc",
                           inferred=True, feature=PICOPLEX_I7),
}
A1_LIBRARY = Construct([
    A1_INDEX_SEGMENTS[seg.feature.id] if seg.feature else seg
    for seg in PICOPLEX_LIBRARY
], name="PicoPLEX DNA-seq well A1 example")


def a1_duplex():
    return Scene.duplex(A1_LIBRARY.segments, label="Inferred A1 architecture",
                        unpaired=tuple(part.name + "'" for part in A1_LIBRARY if part.is_role_token()))


def _picoplex_graph(source: str) -> ProtocolGraph:
    g = ProtocolGraph("PicoPLEX DNA-seq", authority=source)
    cell = g.input("cell", "Endogenous human cells or 6–60 pg purified genomic DNA in Cell Extraction Buffer",
                   MaterialKind.BIOLOGICAL,
                   state=molecule("low-input sample", (role("genomic DNA"),)), primary=True)
    lysis = g.input("lysis_reagent",
                    "Cell Extraction Buffer + Extraction Enzyme Dilution Buffer/Cell Extraction Enzyme "
                    "master mix; 75 °C 10 min, 95 °C 4 min, 22 °C hold (10 µL)",
                    MaterialKind.CONDITION)
    dna = g.product("released_dna", "released genomic DNA", MaterialKind.MOLECULAR,
                    state=molecule("released genomic DNA", (role("genomic DNA"),)))
    g.react("lyse", "Lyse cells and release genomic DNA", StepKind.EXTRACTION,
            ((cell, InputRole.TEMPLATE), (lysis, InputRole.CONDITION)), (dna,))
    quasi = g.input("quasi_random_primers",
                    "Quasi-random primers in Pre-Amp Buffer (common tail ending CTCTTCCGATCT, then N + 10 K; read-backed)",
                    MaterialKind.OLIGO, inferred=True,
                    state=Construct([
                        role("common-tail 5′ bases (Rubicon does not print the primer)"),
                        Segment("common-tail 3′ end (read-backed)", COMMON_TAIL_3PRIME, inferred=True),
                        Segment("quasi-random 3′ bases", QUASI_RANDOM_3PRIME, placeholder=True, inferred=True),
                    ], name="representative quasi-random primer"),
                    source=source + "; " + QRP_READ_SAMPLE)
    preamp_enzyme = g.input("preamp_enzyme",
                            "Pre-Amp Enzyme (the manual does not name it or state strand displacement)",
                            MaterialKind.CATALYST)
    preamp_cycling = g.input("preamp_cycling",
                             "same tube, 15 µL: 95 °C 2 min; 12 × (95 °C 15 s, 15 °C 50 s, "
                             "25 °C 40 s, 35 °C 30 s, 65 °C 40 s, 75 °C 40 s); 4 °C hold",
                             MaterialKind.CONDITION)
    preamp = g.product("preamp_product",
                       "pre-amplification library (Figure 1: accumulating hairpin library)",
                       MaterialKind.MOLECULAR,
                       state=molecule("PicoPLEX preamplification population", (
                           role("common-tail 5′ bases (not printed)"),
                           Segment("common-tail 3′ end (read-backed)", COMMON_TAIL_3PRIME, inferred=True),
                           quasi_random_segment("read1"),
                           role("sampled genomic tract"),
                           quasi_random_segment("read2"),
                           Segment("complement of common-tail 3′ end", revcomp(COMMON_TAIL_3PRIME), inferred=True),
                           role("complement of common-tail 5′ bases"))))
    g.react("preamp", "Multiple cycles of quasi-random priming and linear amplification",
            StepKind.EXTENSION,
            ((dna, InputRole.TEMPLATE), (quasi, InputRole.STRUCTURAL),
             (preamp_enzyme, InputRole.CATALYST), (preamp_cycling, InputRole.CONDITION)),
            (preamp,))
    index_stock = g.input("index_stock", "One selected Dual Index Plate well (A1 representative)",
                          MaterialKind.MOLECULAR)
    i5 = g.product("i5_primer", "8-nt i5 index on the row primer (D501 in A1)",
                   MaterialKind.OLIGO, inferred=True,
                   source=source + " (Figure 4/7 identifies the index interval.)",
                   chemical_state={"unplaced_segments": (A1_INDEX_SEGMENTS[PICOPLEX_I5.id],)})
    i7 = g.product("i7_primer", "8-nt i7 index on the column primer (D701 in A1)",
                   MaterialKind.OLIGO, inferred=True,
                   source=source + " (Figure 4/7 identifies the index interval.)",
                   chemical_state={"unplaced_segments": (
                       Segment("D701 index in the P7 primer orientation", revcomp(I7_INDEXES["D701"]),
                               "cbc", inferred=True, feature=PICOPLEX_I7),)})
    g.react("index_stock_components", "Identify the two primer contributions from one selected well",
            StepKind.GENERIC, ((index_stock,InputRole.TEMPLATE),), (i5,i7),
            changes_molecule=False)
    buffer = g.input("pcr_buffer", "Amplification Buffer", MaterialKind.MOLECULAR)
    water = g.input("pcr_water", "Nuclease-free water for the amplification mixture",
                    MaterialKind.CONDITION)
    pcr = g.input("pcr_enzyme", "Amplification Enzyme", MaterialKind.CATALYST)
    mix = g.product("amplification_mix", "Prepared Amplification Master Mix",
                    MaterialKind.MOLECULAR)
    g.react("assemble_amplification_mix", "Prepare the amplification master mix",
            StepKind.GENERIC, ((buffer, InputRole.TEMPLATE), (water, InputRole.CONDITION),
                               (pcr, InputRole.CATALYST)), (mix,), changes_molecule=False)
    derived_enzyme = g.product("amplification_mix_enzyme", "Enzyme in the prepared mixture",
                               MaterialKind.CATALYST)
    derived_mix = g.product("amplification_mix_components", "Buffer and diluent in the prepared mixture",
                            MaterialKind.MOLECULAR)
    g.react("amplification_mix_inventory", "Identify co-present amplification mix contributions",
            StepKind.GENERIC, ((mix, InputRole.TEMPLATE),), (derived_enzyme, derived_mix),
            changes_molecule=False)
    pcr_cycling = g.input("pcr_cycling",
                          "same tube, 50 µL (optional EvaGreen/fluorescein): 95 °C 4 min; "
                          "4 × (95 °C 20 s, 63 °C 25 s, 72 °C 40 s); "
                          "7 × (95 °C 20 s, 72 °C 55 s); 4 °C hold",
                          MaterialKind.CONDITION)
    library = g.product("library", "dual-index Illumina-compatible PicoPLEX library",
                        MaterialKind.LIBRARY, state=a1_duplex(), chemical_state=A1_LIBRARY, inferred=True,
                        source=source + " (Figure 4/7 indexes, exemplary well A1)")
    g.react("index_pcr", "INFERRED strand placement — amplify and install the dual indexes (example well A1)",
            StepKind.PCR,
            ((preamp, InputRole.TEMPLATE), (i5, InputRole.STRUCTURAL),
             (i7, InputRole.STRUCTURAL), (derived_enzyme, InputRole.CATALYST),
             (derived_mix, InputRole.STRUCTURAL),
             (pcr_cycling, InputRole.CONDITION)), (library,),
            geometry=PCRGeometry.unavailable(
                preamp.state,
                reason="The plate identifies both indexes. The finished product supports the "
                       "KAPA footprints and the read-backed common-tail end; Rubicon does not print "
                       "the indexing-primer orders, so their annealing span on the tail is not disclosed."))
    pooling_source = MANUAL + ", Library Pooling for Purification, p. 12"
    aliquot = g.product("well_a1_pool_aliquot", "Typical 10 µL aliquot of the example A1 library",
                        MaterialKind.LIBRARY, state=library.state, inferred=True)
    stored = g.product("well_a1_remainder", "Remaining example A1 library",
                       MaterialKind.LIBRARY, state=library.state, inferred=True)
    g.react("allocate_well_a1", "Take an aliquot from the example A1 library", StepKind.SPLIT,
            ((library, InputRole.TEMPLATE),), (aliquot, stored),
            changes_molecule=False, source=pooling_source)
    g.mark_terminal(Terminal(stored.id, Disposition.STORED, "Manual storage option at −20 °C."))
    others = g.input("other_libraries",
                     "Equal-volume aliquots of other uniquely dual-indexed PicoPLEX libraries",
                     MaterialKind.LIBRARY, state=PICOPLEX_LIBRARY, inferred=True)
    pooled_view = a1_duplex()
    pooled_view.strand("other wells", others.state.segments,
                       label="Independently indexed libraries from other wells")
    pool = g.product("pooled_libraries", "Equal-volume pool of dual-indexed libraries",
                     MaterialKind.LIBRARY, state=pooled_view, inferred=True)
    g.react("pool", "Combine equal-volume aliquots of the indexed libraries", StepKind.POOL,
            ((aliquot, InputRole.TEMPLATE), (others, InputRole.TEMPLATE)), (pool,),
            changes_molecule=False, source=pooling_source)
    cleanup_aliquot = g.product("cleanup_aliquot", "100 µL portion of the pool for purification",
                                MaterialKind.LIBRARY, state=pool.state, inferred=True)
    pool_remainder = g.product("pool_remainder", "Rest of the pool, if present",
                               MaterialKind.LIBRARY, state=pool.state, inferred=True)
    g.react("allocate_cleanup", "Take the pool aliquot for bead purification", StepKind.SPLIT,
            ((pool, InputRole.TEMPLATE),), (cleanup_aliquot, pool_remainder),
            changes_molecule=False, source=pooling_source)
    g.mark_terminal(Terminal(pool_remainder.id, Disposition.UNRESOLVED,
                             "Pool volume depends on the number of libraries combined."))
    g.declare_reviewed_scope(("allocate_well_a1", "allocate_cleanup"), pooling_source)
    cleanup_source = MANUAL + ", Library Purification Protocol, p. 13."
    ampure = g.input("ampure", "AMPure XP 1:1 (100 µL + 100 µL pool), two 80% ethanol washes",
                     MaterialKind.SELECTION)
    pellet = g.product("ampure_pool_pellet", "Washed beads carrying the pooled library",
                       MaterialKind.LIBRARY, state=cleanup_aliquot.state, inferred=True)
    waste = g.product("ampure_supernatant", "supernatant and washes with unincorporated primers",
                      MaterialKind.WASTE)
    g.react("ampure_cleanup", "Purify the pool on AMPure XP beads", StepKind.CLEANUP,
            ((cleanup_aliquot, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)), (pellet, waste),
            changes_molecule=False, source=cleanup_source)
    g.discard(waste, "unincorporated primers and reagents removed with the bead supernatant")
    te = g.input("ampure_pool_elution_buffer", "50 µL of 1× TE, pH 8.0", MaterialKind.CONDITION)
    clean = g.product("purified_pool", "Cleared PicoPLEX library eluate in a fresh tube",
                      MaterialKind.LIBRARY, state=pellet.state, inferred=True)
    spent_beads = g.product("ampure_pool_spent_beads", "Beads left after transfer of the pooled eluate",
                            MaterialKind.WASTE)
    g.react("recover_pool_eluate", "Transfer the cleared pooled-library eluate", StepKind.CLEANUP,
            ((pellet, InputRole.TEMPLATE), (te, InputRole.CONDITION)), (clean, spent_beads),
            changes_molecule=False, source=cleanup_source)
    g.discard(spent_beads, "The guide retains the cleared eluate for quantification.")
    g.declare_reviewed_scope((te.id, "recover_pool_eluate"), cleanup_source)
    assay_source = MANUAL + ", Library Quantification, p. 14; KAPA KR0405 v8.17 Product Description."
    sample = g.product("qpcr_aliquot", "Analytical aliquot from the purified pool",
                       MaterialKind.QC, state=clean.state, inferred=True)
    retained = g.product("retained_library", "Purified pool retained for clustering",
                         MaterialKind.LIBRARY,state=clean.state,inferred=True)
    g.react("allocate_pool_qpcr", "Reserve a separate sample for the manual’s qPCR option",
            StepKind.SPLIT,((clean,InputRole.TEMPLATE),),(sample,retained),
            changes_molecule=False,source=assay_source)
    dilution_range = g.input("qpcr_dilution_range", "Manual’s 50,000- to 500,000-fold dilution range",
                             MaterialKind.CONDITION, source=assay_source)
    diluted = g.product("diluted_qpcr_aliquot", "Diluted purified-pool template for the KAPA assay",
                        MaterialKind.QC, state=sample.state, source=assay_source)
    g.react("dilute_pool_qpcr", "Dilute the withdrawn pool aliquot for qPCR", StepKind.GENERIC,
            ((sample, InputRole.TEMPLATE), (dilution_range, InputRole.CONDITION)), (diluted,),
            changes_molecule=False, source=assay_source)
    assay = g.input("pool_qpcr_assay", "KAPA Library Quantification Kit for Illumina",
                    MaterialKind.CONDITION)
    primer_mix = g.input("pool_qpcr_primers", "Shared KAPA Library Quantification Primer Premix",
                         MaterialKind.MOLECULAR, source=assay_source)
    forward = g.product("kapa_p5", "KAPA Primer 1, P5 footprint", MaterialKind.OLIGO,
                        state=Construct([Segment("KAPA Primer 1", KAPA_P5)]), source=assay_source)
    reverse = g.product("kapa_p7", "KAPA Primer 2, P7 footprint", MaterialKind.OLIGO,
                        state=Construct([Segment("KAPA Primer 2", KAPA_P7)]), source=assay_source)
    g.react("kapa_inventory", "Identify the two primer species in the KAPA premix",
            StepKind.GENERIC, ((primer_mix, InputRole.TEMPLATE),), (forward, reverse),
            changes_molecule=False, source=assay_source)
    measured = g.product("measured_pool_qpcr", "Analytical qPCR measurement", MaterialKind.QC)
    concentration = g.product("measured_pool_concentration", "Estimated concentration for clustering",
                              MaterialKind.CONDITION)
    contacts = StrandPCRGeometry(diluted.state, (
        PCRStrandContact("bottom", forward.id, forward.state, len(KAPA_P5)),
        PCRStrandContact("top", reverse.id, reverse.state, len(KAPA_P7)),
    ), "The assay targets only the two supported P5 and P7 footprint intervals on this representative member.")
    qpcr_mix = g.input("pool_qpcr_master_mix", "KAPA SYBR FAST qPCR Master Mix",
                       MaterialKind.CATALYST, source=assay_source)
    g.react("quantify_pool", "Estimate amplifiable library concentration",
            StepKind.PCR, ((diluted, InputRole.TEMPLATE), (assay, InputRole.CONDITION),
                           (forward, InputRole.STRUCTURAL), (reverse, InputRole.STRUCTURAL),
                           (qpcr_mix, InputRole.CATALYST)),
            (measured, concentration), geometry=contacts, source=assay_source)
    g.mark_terminal(Terminal(measured.id,Disposition.QC,"Independent qPCR observation."))
    quantified = g.product("quantified_library", "Quantified pool for Illumina sequencing",
                           MaterialKind.LIBRARY, state=clean.state, inferred=True)
    g.react("prepare_measured_library", "Prepare the retained pool using the measured concentration",
            StepKind.GENERIC,((retained,InputRole.TEMPLATE),(concentration,InputRole.CONDITION)),
            (quantified,),changes_molecule=False,source=assay_source)
    g.declare_reviewed_scope(("allocate_pool_qpcr", "dilute_pool_qpcr", dilution_range.id, diluted.id,
                              assay.id, primer_mix.id, "kapa_inventory",
                              forward.id, reverse.id, qpcr_mix.id, "quantify_pool",
                              "prepare_measured_library", quantified.id), assay_source)
    load_source = MANUAL + ", Sequencing Recommendations, p. 15."
    phix = g.input("phix_balance", "PhiX for base diversity (at least 5% in the loading mixture)",
                   MaterialKind.LIBRARY, source=load_source)
    miseq = g.input("miseq_v3_example", "MiSeq v3 example at 16 pM starting concentration for a 300 bp average library size",
                    MaterialKind.CONDITION, source=load_source)
    mixture = g.product("miseq_loading_mix", "Retained PicoPLEX library in the recommended MiSeq loading mixture",
                        MaterialKind.LIBRARY, state=quantified.state, inferred=True, source=load_source)
    g.react("prepare_miseq_load", "Combine the quantified pool with PhiX before the recommended MiSeq load",
            StepKind.POOL, ((quantified, InputRole.TEMPLATE), (phix, InputRole.TEMPLATE),
                            (miseq, InputRole.CONDITION)), (mixture,),
            changes_molecule=False, source=load_source)
    cluster_reagents = g.input("miseq_cluster_reagents", "Standard Illumina cluster amplification reagents",
                              MaterialKind.CATALYST, source=load_source)
    cluster_state = Scene()
    cluster_state.strand("A1 cluster strand", A1_LIBRARY.segments,
                         label="Representative A1 cluster strand; surface attachment open")
    loaded = g.product("loaded_library", "PicoPLEX templates clustered for the recommended MiSeq example",
                       MaterialKind.LIBRARY, state=cluster_state, inferred=True, source=load_source)
    g.react("amplify_flow_cell_clusters", "Amplify library molecules into flow-cell clusters",
            StepKind.EXTENSION, ((mixture, InputRole.TEMPLATE), (cluster_reagents, InputRole.CATALYST)),
            (loaded,), source=load_source,
            reason="The manual recommends standard Illumina cluster amplification. Exact tethering "
                   "and sequencing-primer contacts remain open.")
    g.declare_reviewed_scope((phix.id, miseq.id, "prepare_miseq_load", mixture.id, cluster_reagents.id,
                              "amplify_flow_cell_clusters", loaded.id), load_source)
    g.sequence(loaded, SequencingPlan(
        library=A1_LIBRARY, acquisition="unspecified", limitation=READ_LIMITATION))
    g.annotate(SourceDiscrepancy(
        "cell", "Purified-DNA input range is worded two ways",
        (SourceClaim(f"{MANUAL}, Starting Material: Genomic DNA (p. 6)",
                     "small amounts (less than 6 pg to 60 pg) of purified genomic DNA"),
         SourceClaim(f"{MANUAL}, Cell Lysis Protocol step 1 (p. 8)",
                     "cells (1 to 10) or DNA (6-60 pg)")),
        "The model uses the protocol-step range 6–60 pg; the positive control uses 15 pg.",
        "Both statements are in the same manual revision.",
        "Whether inputs below 6 pg are supported is not stated elsewhere in the manual."))
    g.declare_reviewed_scope((
        "cell", "lysis_reagent", "lyse", "quasi_random_primers", "preamp_enzyme",
        "preamp_cycling", "preamp", "preamp_product", "index_stock", "index_stock_components", "i5_primer", "i7_primer",
        "pcr_enzyme", "pcr_buffer", "pcr_water", "assemble_amplification_mix",
        "amplification_mix_inventory", "pcr_cycling", "index_pcr", "library", "pool", "pooled_libraries",
        "other_libraries", "ampure", "ampure_cleanup", "purified_pool"), source)
    return g.require_publishable()


def _index_rows() -> tuple[str, ...]:
    i5 = " · ".join(f"{k} {v}" for k, v in I5_INDEXES.items())
    i7 = " · ".join(f"{k} {v}" for k, v in I7_INDEXES.items())
    return (f"<b>i5 indexes (plate rows A–H):</b> {i5}",
            f"<b>i7 indexes (plate columns 1–6):</b> {i7}",
            "<i>As printed in manual Figures 4 and 7. Rubicon does not print the complete "
            "indexing-primer orders; the library arms are drawn as inferred TruSeq HT sequence.</i>")


source = ('Rubicon Genomics (now Takara Bio) <a href="https://takara.co.kr/file/manual/pdf/'
          'PicoPLEX-DNA-seq-Manual-QAM-106-002-updated%28RB3381%29.pdf">'
          'PicoPLEX DNA-seq Instruction Manual QAM-106-002</a> (Cat# R300381).')
spec = SimpleNamespace(
    TITLE="PicoPLEX DNA-seq — quasi-random preamplification with dual indexing",
    NOTES="01_picoplex-dna-seq.html", SOURCE=source,
    SUMMARY=("The walkthrough follows released genomic DNA into preamplification. Quasi-random priming "
             "contributes sequence at both ends, and the following amplification adds "
             "two physical sample indexes. The kit guidance describes quasi-random bases "
             "in the first 11 read cycles and recommends trimming 14 bases for alignment."),
    CAVEAT=("Figure 4/7 gives the 8-nt indexes. The amplification view uses well A1 "
            "(D501/D701) as an example. INFERRED — the index strand assignment follows "
            "the matching Illumina TruSeq CD index convention. The "
            f'<a href="{RUBICON_QUICK_PROTOCOL}">period Rubicon quick protocol</a> identifies these '
            "eight-base words as TruSeq HT indexes. The KAPA assay supports the two footprint "
            "intervals in the retained library. INFERRED — the adapter arms are drawn as the TruSeq HT "
            "sequence. Read-through in a bounded sample of the GM12878.QRP deposit supports the "
            "Read 2-side arm start (AGATCGGAAGAGCACACG) directly after 11 quasi-random bases whose "
            "10 genome-proximal positions are G/T on the primer strand. Rubicon does not print the "
            "quasi-random primer tail or the indexing primers, so their 5′ bases are not shown. "
            '<a href="https://support-docs.illumina.com/SHARE/AdapterSequences/Content/CDIndexes.htm">'
            'Illumina TruSeq CD index sequences</a>.'),
    oligos=_index_rows, FINAL_LIBRARY=PICOPLEX_LIBRARY,
    FINAL_CAPTION=("Illumina-compatible dual-index library as the manual describes it. "
                   "INFERRED — TruSeq HT arms and read-backed quasi-random bases (K = G/T, M = A/C). "
                   "Libraries are "
                   "~300–1000 bp in total (~200–900 bp inserts)."),
    SEQ_PRIMERS=(),
    SEQUENCING_ENDING=("The purified pool is sequenced with standard Illumina reagents "
                       "for multiplexed libraries (starting point: 16 pM on MiSeq v3 "
                       "with at least 5% PhiX). The manual sets no read lengths."),
    SEQUENCING_UNAVAILABLE=("Rubicon does not print its quasi-random or indexing primers; the TruSeq HT "
                            "arms are inferred."),
    READ_SPECS=(sp.read_spec("Read 1", QRP_READ1_CYCLES,
                             f"{QRP_DARK_CYCLES} dark cycles precede the imaged genomic read", "include"),
                sp.read_spec("Index 1 (i7)", QRP_INDEX_CYCLES, "Imaged sample index cycles", "demultiplex"),
                sp.read_spec("Index 2 (i5)", QRP_INDEX_CYCLES, "Imaged sample index cycles", "demultiplex")))


def protocol_graph() -> ProtocolGraph:
    return _picoplex_graph(source)

spec.protocol_graph = protocol_graph
globals().update(vars(spec))
