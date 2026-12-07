"""PicoPLEX DNA-seq (Rubicon Genomics manual QAM-106-002) protocol declaration."""
from __future__ import annotations

from types import SimpleNamespace

from chemdraw import Construct, Scene, Segment, feature
from pcr import PCRGeometry
from protocol_graph import (InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceDiscrepancy, StepKind, Terminal, Disposition)
from protocol_model import molecule, role
import seqprimers as sp


MANUAL = "PicoPLEX DNA-seq Instruction Manual QAM-106-002"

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
PICOPLEX_LIBRARY = Construct([
    role("Illumina-compatible P5-side end"),
    role("i5 sample index", tag="cbc", length_bp=8, molecular_feature=PICOPLEX_I5),
    role("read-one common handle"),
    role("quasi-random primer-derived bases", length_bp=QUASI_RANDOM_CYCLES),
    role("single-cell genomic insert"),
    role("quasi-random primer-derived bases (opposite end)", length_bp=QUASI_RANDOM_CYCLES),
    role("read-two common handle"),
    role("i7 sample index", tag="cbc", length_bp=8, molecular_feature=PICOPLEX_I7),
    role("Illumina-compatible P7-side end"),
], name="PicoPLEX DNA-seq dual-index library")


# Manual Figures 4 and 7 identify the D501/D701 pair in well A1. The
# cited Illumina pooling guide identifies the same pair, and Illumina 1000000002694
# places the forward i5 and sample-sheet i7 strings on its displayed adapter strand.
# Transfer that strand convention only. The proprietary flanking regions stay symbolic.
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


def _picoplex_graph(source: str) -> ProtocolGraph:
    g = ProtocolGraph("PicoPLEX DNA-seq", authority=source)
    cell = g.input("cell", "one to ten cells (≤2.5 µL PBS) or 6–60 pg purified DNA in Cell Extraction Buffer",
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
                    "proprietary quasi-random primers in Pre-Amp Buffer",
                    MaterialKind.OLIGO, inferred=True,
                    source=source + " (primer sequences proprietary)")
    preamp_enzyme = g.input("preamp_enzyme",
                            "Pre-Amp Enzyme (identity and strand-displacement activity not stated)",
                            MaterialKind.CATALYST)
    preamp_cycling = g.input("preamp_cycling",
                             "same tube, 15 µL: 95 °C 2 min; 12 × (95 °C 15 s, 15 °C 50 s, "
                             "25 °C 40 s, 35 °C 30 s, 65 °C 40 s, 75 °C 40 s); 4 °C hold",
                             MaterialKind.CONDITION)
    preamp = g.product("preamp_product",
                       "pre-amplification library (Figure 1: accumulating hairpin library)",
                       MaterialKind.MOLECULAR,
                       state=molecule("PicoPLEX preamplification population", (
                           role("quasi-random primer common tail"),
                           role("quasi-random primer-derived bases"),
                           role("sampled genomic tract"),
                           role("complement of quasi-random primer and tail"))))
    g.react("preamp", "Multiple cycles of quasi-random priming and linear amplification",
            StepKind.EXTENSION,
            ((dna, InputRole.TEMPLATE), (quasi, InputRole.STRUCTURAL),
             (preamp_enzyme, InputRole.CATALYST), (preamp_cycling, InputRole.CONDITION)),
            (preamp,))
    index_stock = g.input("index_stock", "One selected Dual Index Plate well (A1 representative)",
                          MaterialKind.MOLECULAR)
    i5 = g.product("i5_primer", "8-nt i5 index on the row primer (D501 in A1)",
                   MaterialKind.OLIGO, inferred=True,
                   chemical_state={"unplaced_segments": (A1_INDEX_SEGMENTS[PICOPLEX_I5.id],)})
    i7 = g.product("i7_primer", "8-nt i7 index on the column primer (D701 in A1)",
                   MaterialKind.OLIGO, inferred=True,
                   chemical_state={"unplaced_segments": (A1_INDEX_SEGMENTS[PICOPLEX_I7.id],)})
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
                        MaterialKind.LIBRARY, state=A1_LIBRARY, inferred=True,
                        source=source + " (Figure 4/7 indexes, exemplary well A1)")
    g.react("index_pcr", "INFERRED strand placement — amplify and install the dual indexes (example well A1)",
            StepKind.PCR,
            ((preamp, InputRole.TEMPLATE), (i5, InputRole.STRUCTURAL),
             (i7, InputRole.STRUCTURAL), (derived_enzyme, InputRole.CATALYST),
             (derived_mix, InputRole.STRUCTURAL),
             (pcr_cycling, InputRole.CONDITION)), (library,),
            geometry=PCRGeometry.unavailable(
                preamp.state,
                reason="Figure 4/7 specifies the indexes; their physical primer-binding sites and "
                       "complete primer sequences remain unassigned."))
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
    pooled_view = Scene()
    pooled_view.strand("example A1", aliquot.state.segments,
                       label="INFERRED — example A1 library in the pool")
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
    ampure = g.input("ampure", "AMPure XP 1:1 (100 µL + 100 µL pool), two 80% ethanol washes, "
                     "50 µL TE elution", MaterialKind.SELECTION)
    clean = g.product("purified_pool", "AMPure-purified pooled PicoPLEX library",
                      MaterialKind.LIBRARY, state=cleanup_aliquot.state, inferred=True)
    waste = g.product("ampure_supernatant", "supernatant and washes with unincorporated primers",
                      MaterialKind.WASTE)
    g.react("ampure_cleanup", "Purify the pool on AMPure XP beads", StepKind.CLEANUP,
            ((cleanup_aliquot, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)), (clean, waste),
            changes_molecule=False)
    g.discard(waste, "unincorporated primers and reagents removed with the bead supernatant")
    assay_source = MANUAL + ", Library Quantification, p. 14; KAPA KR0405 v8.17 Product Description."
    sample = g.product("qpcr_aliquot", "Analytical aliquot from the purified pool",
                       MaterialKind.QC, state=clean.state, inferred=True)
    retained = g.product("retained_library", "Purified pool retained for clustering",
                         MaterialKind.LIBRARY,state=clean.state,inferred=True)
    g.react("allocate_pool_qpcr", "Reserve a separate sample for the manual’s qPCR option",
            StepKind.SPLIT,((clean,InputRole.TEMPLATE),),(sample,retained),
            changes_molecule=False,source=assay_source)
    assay = g.input("pool_qpcr_assay", "KAPA Library Quantification Kit for Illumina",
                    MaterialKind.CONDITION)
    primer_mix = g.input("pool_qpcr_primers", "Shared KAPA Library Quantification Primer Premix targeting P5/P7",
                         MaterialKind.MOLECULAR)
    measured = g.product("measured_pool_qpcr", "Analytical qPCR measurement", MaterialKind.QC)
    concentration = g.product("measured_pool_concentration", "Estimated concentration for clustering",
                              MaterialKind.CONDITION)
    g.react("quantify_pool", "Estimate amplifiable library concentration",
            StepKind.GENERIC,((sample,InputRole.TEMPLATE),(assay,InputRole.CONDITION),
                              (primer_mix,InputRole.STRUCTURAL)),
            (measured,concentration),changes_molecule=False,source=assay_source)
    g.mark_terminal(Terminal(measured.id,Disposition.QC,"Independent qPCR observation."))
    loaded = g.product("loaded_library", "Quantified pool for Illumina sequencing",
                       MaterialKind.LIBRARY,state=clean.state,inferred=True)
    g.react("prepare_measured_library", "Prepare the retained pool using the measured concentration",
            StepKind.GENERIC,((retained,InputRole.TEMPLATE),(concentration,InputRole.CONDITION)),
            (loaded,),changes_molecule=False,source=assay_source)
    g.declare_reviewed_scope(("allocate_pool_qpcr",assay.id,primer_mix.id,"quantify_pool",
                              "prepare_measured_library",loaded.id),assay_source)
    g.sequence(loaded, SequencingPlan(
        limitation="Illumina compatibility and dual indexes are published, but primer landing bases are not.",
        acquired_roles=("Read 1", "Index 1 (i7)", "Index 2 (i5)", "Read 2"),
        read_lengths={"Index 1 (i7)": 8, "Index 2 (i5)": 8},
        read_uses={"Read 1": "include", "Index 1 (i7)": "demultiplex",
                   "Index 2 (i5)": "demultiplex", "Read 2": "include"}))
    g.annotate(SourceDiscrepancy(
        "purified_pool", "Quasi-random read prefix: 11 cycles stated, 14 bases trimmed",
        (SourceClaim(f"{MANUAL}, Analysis of the Sequencing Reads (p. 15)",
                     f"the first {QUASI_RANDOM_CYCLES} cycles of each read contain quasi-random bases"),
         SourceClaim(f"{MANUAL}, Analysis of the Sequencing Reads (p. 15)",
                     f"trim the initial {TRIM_BASES} bases from each read or begin at base 15")),
        f"The library shows {QUASI_RANDOM_CYCLES}-nt quasi-random primer-derived regions at both "
        f"insert ends; the read table follows the manual's {TRIM_BASES}-base trim.",
        "Both numbers appear in the same paragraph of the manual.",
        "The manual does not explain the extra three trimmed bases (for example a fixed primer "
        "segment or a safety margin)."))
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
            "<i>As printed in manual Figures 4 and 7. Complete amplification primer sequences "
            "remain unassigned.</i>")


source = ('Rubicon Genomics (now Takara Bio) <a href="https://takara.co.kr/file/manual/pdf/'
          'PicoPLEX-DNA-seq-Manual-QAM-106-002-updated%28RB3381%29.pdf">'
          'PicoPLEX DNA-seq Instruction Manual QAM-106-002</a> (Cat# R300381).')
spec = SimpleNamespace(
    TITLE="PicoPLEX DNA-seq — quasi-random preamplification with dual indexing",
    NOTES="01_picoplex-dna-seq.html", SOURCE=source,
    SUMMARY=("Single-cell DNA is lysed, copied through 12 cycles of proprietary "
             "quasi-random priming and linear amplification, then exponentially "
             "amplified in the same tube with one of 48 dual-index pairs. The "
             "indexed libraries are pooled and purified once on AMPure XP beads."),
    CAVEAT=("Figure 4/7 gives the 8-nt indexes. The amplification view uses well A1 "
            "(D501/D701) as an example. INFERRED — the index strand assignment follows "
            "the matching Illumina TruSeq CD index convention. The quasi-random primers, "
            "common handles and full adapter sequences remain unassigned. "
            '<a href="https://support-docs.illumina.com/SHARE/AdapterSequences/Content/CDIndexes.htm">'
            'Illumina TruSeq CD index sequences</a>.'),
    oligos=_index_rows, FINAL_LIBRARY=PICOPLEX_LIBRARY,
    FINAL_CAPTION=("Illumina-compatible dual-index library as the manual describes it. "
                   "Bracketed regions are proprietary. The manual does not give enough "
                   "bases to compute where the sequencing primers land. Libraries are "
                   "~300–1000 bp in total (~200–900 bp inserts)."),
    SEQ_PRIMERS=(),
    SEQUENCING_ENDING=("The purified pool is sequenced with standard Illumina reagents "
                       "for multiplexed libraries (starting point: 16 pM on MiSeq v3 "
                       "with at least 5% PhiX). The exact primer landing bases are not "
                       "disclosed, and the manual sets no read lengths."),
    SEQUENCING_UNAVAILABLE=("The commercial common handles and full adapter "
                            "sequences are proprietary."),
    READ_SPECS=(sp.read_spec("Read 1", None,
                             f"first {QUASI_RANDOM_CYCLES} cycles quasi-random primer bases "
                             f"(manual: trim {TRIM_BASES}), then genomic insert", "include"),
                sp.read_spec("Index 1 (i7)", 8, "i7 sample index (D701–D706)", "demultiplex"),
                sp.read_spec("Index 2 (i5)", 8, "i5 sample index (D501–D508)", "demultiplex"),
                sp.read_spec("Read 2", None,
                             f"first {QUASI_RANDOM_CYCLES} cycles quasi-random primer bases "
                             f"(manual: trim {TRIM_BASES}), then genomic insert from the opposite end",
                             "include")))


def protocol_graph() -> ProtocolGraph:
    return _picoplex_graph(source)

spec.protocol_graph = protocol_graph
globals().update(vars(spec))
