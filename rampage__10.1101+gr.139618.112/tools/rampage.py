"""RAMPAGE promoter-profiling workflow.

Source scope (bounded pass 2026-10-17-breadth-first-16):
- Batut et al. 2013 Genome Research (PMC3530677 JATS) Methods "Library preparation
  and sequencing", "Sequencing reads alignment" and duplicate removal.
- Batut & Gingeras 2013 Current Protocols 25B.11 (PMC4372803 author manuscript JATS):
  Synthetic oligonucleotides, Sequence barcodes and Basic Protocol steps 1-42.
- Typeset Current Protocols Supplement 104 pages 25B.11.3-25B.11.5 as reproduced in
  Philippe Batut's CSHL thesis (Appendix 1, PDF pp. 122-124): materials list and
  Table 25B.11.1 (the 40 rampage_TS_01-40 TSOs).
"""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
import illumina as il
import seqprimers as sp
from batch_ngs import seg
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (DepositedReadLayout, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind, Terminal, Disposition)

TITLE = "RAMPAGE — paired-end promoter profiling"
NOTES = "01_rampage.html"
SOURCE = 'Defining paper: <a href="https://doi.org/10.1101/gr.139618.112">Batut et al. (2013)</a>; detailed protocol: <a href="https://doi.org/10.1002/0471142727.mb25b11s104">Batut &amp; Gingeras (2013)</a>.'
SUMMARY = "Template switching tags 5′-complete cDNA, cap trapping enriches genuine capped molecules, and paired-end sequencing connects a base-resolution transcription start site to downstream transcript sequence."
CAVEAT = ("The 40 six-base TSO barcodes are read from Table 25B.11.1 of the typeset "
          "Current Protocols article as reproduced in Philippe Batut's CSHL thesis "
          "(the publisher's Supplementary File 1 remains behind PMC's download gate). "
          "Which barcode each sample of the defining study used is printed in that "
          "paper's Supplemental Methods/Table S1, which was not read, so the inline "
          "barcode is drawn as a placeholder. The initial PCR views follow the two "
          "primer extensions on a representative native cDNA.")

# Batut & Gingeras 2013, Synthetic oligonucleotides (PMC4372803 lines 188-228).
TSO_HANDLE = "TAGTCGAACTGAAGGTCTCCAGCA"          # rampage_TS_** 5' part = rampage_r1
RT_HANDLE = "TAGTCGAACGAAGGTCTCCGAACCGCTCTTCCGATCT"   # rampage_RT 5' of (N)15
PCR_F_TAIL_3P = "TAGTCGAACTGAAGG"                # rampage_F 3' part after P5
SBS8 = il.PE_READ2_PRIMER   # Illumina SBS8 Read 2 primer
R1_PRIMER = TSO_HANDLE
R2_PRIMER = SBS8
RAMPAGE_F = il.P5 + PCR_F_TAIL_3P
RAMPAGE_R = il.P7 + SBS8
if not TSO_HANDLE.startswith(PCR_F_TAIL_3P):
    raise ValueError("rampage_F 3' end must copy the TSO handle")


def common_suffix(a: str, b: str) -> int:
    n = 0
    while n < min(len(a), len(b)) and a[-1 - n] == b[-1 - n]:
        n += 1
    return n


# rampage_R carries the complete SBS8 site, but only its 3' end repeats the RT-primer
# handle: the first RT_HANDLE bases are replaced by the PCR primer's 5' tail.
RT_R_OVERLAP = common_suffix(RT_HANDLE, SBS8)

# Table 25B.11.1, typeset Current Protocols Suppl. 104 p. 25B.11.5 (thesis PDF p. 124),
# bold library-identification barcodes of rampage_TS_01 ... rampage_TS_40 in order.
TSO_BARCODES = (
    "AGGTAA", "CACTAC", "TTGGTC", "GTGTCA", "GCCGAA", "TGATCA", "CTGTAT", "CGACTG",
    "TTCCAG", "ACTCTT", "GGATAC", "TTAACG", "GAGTGC", "AAGGAC", "CGCGTT", "ATGCGT",
    "ATAAGC", "ATCTCC", "TAACTC", "ATAGAG", "AGCCTA", "TGTAGT", "AAACGG", "CCTACG",
    "ACTAGA", "CCCTCT", "GGTATA", "GATCCC", "CAATGT", "GCGTTG", "AACTGA", "CCAATA",
    "GCGACT", "GGGGAT", "TCTTCC", "GAACAT", "TCGAAG", "TGCTGC", "CTGCTA", "GACGTG")


def min_pairwise_hamming(codes=TSO_BARCODES) -> int:
    return min(sum(x != y for x, y in zip(a, b))
               for i, a in enumerate(codes) for b in codes[i + 1:])


BARCODE = feature("sample_inline", "sample_index", "whitelist",
                  whitelist="Batut & Gingeras 2013 Table 25B.11.1 (rampage_TS_01-40)")
RT_N15 = feature("rt_random_15mer", "umi", "degenerate",
                 note="RT-primer (N)15; used with alignment coordinates as a "
                      "pseudo-random barcode for duplicate collapsing")


def tso_oligo():
    return [seg("Read 1 handle", TSO_HANDLE, "r1"),
            seg("library barcode", "B"*6, "cbc", placeholder=True, feature=BARCODE),
            seg("rGrGrG (riboguanosines)", "GGG")]


def rt_primer_oligo():
    return [seg("RT handle", RT_HANDLE, "r2"),
            seg("random 15-mer", "N"*15, placeholder=True, feature=RT_N15)]


NATIVE_CDNA = Construct([
    *rt_primer_oligo(),
    seg("Unknown cDNA insert", "X" * 42, placeholder=True),
    *complement_segments(tso_oligo()),
], name="Representative released single-stranded cDNA")
_FIRST_COPY = PrimerExtension(
    NATIVE_CDNA, Construct([seg("rampage_F", RAMPAGE_F)], name="rampage_F"),
    len(PCR_F_TAIL_3P), "rampage_F binds the copied TSO handle.",
)
_SECOND_COPY = PrimerExtension(
    _FIRST_COPY.product("First rampage_F extension"),
    Construct([seg("rampage_R", RAMPAGE_R)], name="rampage_R"),
    RT_R_OVERLAP, "rampage_R binds the copied RT handle with its terminal overlap.",
)
FINAL_LIBRARY = Construct([
    seg("P5", il.P5, "p5"), seg("custom Read 1 site", R1_PRIMER, "r1"),
    seg("inline library barcode", "B"*6, "cbc", placeholder=True, feature=BARCODE),
    seg("TSO-derived GGG", "GGG"),
    seg("5-prime-complete cDNA", "X"*42, placeholder=True),
    seg("random-primed 15 nt", "N"*15, placeholder=True, feature=RT_N15),
    seg("SBS8 Read 2 site reverse complement", revcomp(R2_PRIMER), "r2"),
    seg("P7 reverse complement", il.P7_RC, "p7")], name="RAMPAGE library")
SEQ_PRIMERS = (
    sp.custom("Read 1", "RAMPAGE custom Read 1 (rampage_r1)", R1_PRIMER,
              "Batut & Gingeras 2013, Synthetic oligonucleotides"),
    sp.custom("Read 2", "Illumina SBS8 Read 2", R2_PRIMER,
              "Batut & Gingeras 2013, Synthetic oligonucleotides"),
)
# Batut et al. 2013 Methods: HiSeq 2x101 for embryo, larva/pupa libraries;
# the adult library was GAIIx 2x76.
READ_LENGTHS = {"Read 1": 101, "Read 2": 101}
EMBRYO_DEPOSIT = DepositedReadLayout(
    "SRR424687", tuple(READ_LENGTHS.items()), "https://www.ncbi.nlm.nih.gov/sra/SRR424687",
)
if sp.verify(FINAL_LIBRARY, SEQ_PRIMERS, required_roles=("Read 1", "Read 2")):
    raise ValueError("RAMPAGE custom sequencing primers do not land on the final library")
FINAL_CAPTION = ("Paired-end RAMPAGE library (embryo and larva/pupa HiSeq runs, 2×101; the "
                 "adult GAIIx run was 2×76). Read 1 starts with the 6-base library barcode "
                 "and the TSO-derived G stretch, then the transcription start; Read 2 starts "
                 "in the random-primed 15 nt.")
SEQUENCING_INTRO = ("Read 1 (custom rampage_r1) identifies the library barcode and the "
                    "transcription start boundary; Read 2 (standard SBS8) supplies the "
                    "RT-primer 15-mer and downstream transcript connectivity. The raw read lengths include these "
                    "technical intervals before trimming for alignment. The published analysis "
                    "uses the RT-primer 15-mer together with alignment start, end and splice "
                    "coordinates to distinguish duplicate reads from independent identical inserts.")


def oligos():
    return [
        "rampage_TS_** (TSO): 5′-TAGTCGAACTGAAGGTCTCCAGCA<b>NNNNNN</b>rGrGrG-3′ "
        f"— six-base barcode, one of {len(TSO_BARCODES)} (Table 25B.11.1); last three residues riboguanosines",
        f"rampage_RT: 5′-{RT_HANDLE}(N)15-3′",
        f"rampage_F: 5′-{RAMPAGE_F}-3′",
        f"rampage_R: 5′-{RAMPAGE_R}-3′ — only its 3′ {RT_R_OVERLAP} bases repeat the rampage_RT handle",
        f"rampage_r1 (custom Read 1): 5′-{R1_PRIMER}-3′; Read 2: Illumina SBS8 5′-{R2_PRIMER}-3′",
    ]


def cap_tag_view(cap, terminal_ribose, *, switched=True, trimmed=False):
    """Representative capped RNA–cDNA hybrid with the noncopied arms visible."""
    cdna = list(NATIVE_CDNA)
    if not switched:
        cdna = cdna[:3]
    copied_interval = Segment("Copied RNA interval", "X" * len(cdna[2].top), placeholder=True)
    primed_interval = Segment("RNA at the random-primer contact", "X" * len(cdna[1].top),
                              placeholder=True)
    rna = [copied_interval, primed_interval]
    if not trimmed:
        rna.append(Segment("Uncopied RNA 3′ interval", "[RNA beyond the random primer]",
                           placeholder=True))
    view = Scene()
    view.strand("selected RNA", rna, label="Representative selected capped RNA",
                mod5=cap, mod3=terminal_ribose)
    view.anneal("cDNA", cdna, to="selected RNA",
                pair=(cdna[2].name, copied_interval.name),
                unpaired=(cdna[0].name, *(part.name for part in cdna[3:])),
                label="Representative first cDNA with copied TSO" if switched else
                      "Representative first cDNA before template switching")
    return view


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    rna = graph.input("rna", "DNase I-treated total RNA (5 µg; 2–3 µg when pooling)",
                      MaterialKind.MOLECULAR, primary=True)
    tex = graph.input("tex", "Terminator 5′-phosphate-dependent exonuclease, 30 °C 90 min",
                      MaterialKind.CATALYST)
    tex_source = "Batut and Gingeras, RAMPAGE detailed protocol, steps 3–4"
    digested = graph.product("tex_reaction", "TEX-treated RNA and co-present digestion fragments",
                             MaterialKind.MOLECULAR)
    graph.react("tex_digest_step", "Digest susceptible 5′-monophosphate RNA with TEX",
                StepKind.DIGESTION, ((rna, InputRole.TEMPLATE), (tex, InputRole.CATALYST)),
                (digested,), source=tex_source)
    beads = graph.input("tex_cleanup_beads", "RNAClean XP beads", MaterialKind.SELECTION,
                        source=tex_source)
    tex_rna = graph.product("tex_rna", "RNAClean eluate enriched for resistant RNA",
                            MaterialKind.MOLECULAR)
    waste = graph.product("tex_digest", "Removed RNAClean supernatant and wash fractions",
                          MaterialKind.WASTE)
    graph.react("tex_cleanup", "Recover treated RNA using RNAClean XP",
                StepKind.CLEANUP, ((digested, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (tex_rna, waste), source=tex_source)
    graph.discard(waste, "Removed by RNAClean; exact residual digestion products remain open.")
    graph.declare_reviewed_scope((beads.id, "tex_cleanup"), tex_source)
    rt_primer = graph.input("rt_primer", "rampage_RT: RT handle plus (N)15",
                            MaterialKind.OLIGO,
                            state=Construct(rt_primer_oligo(), name="rampage_RT"))
    tso = graph.input("tso", "rampage_TS_**: barcoded rGrGrG-ended TSO",
                      MaterialKind.OLIGO, state=Construct(tso_oligo(), name="rampage_TS_**"))
    rt = graph.input("reverse_transcriptase",
                     "SuperScript III with sorbitol/trehalose and betaine; 22 °C 1 min, 42 °C 30 min, 75 °C 15 min",
                     MaterialKind.CATALYST)
    rt_source = "Batut and Gingeras, RAMPAGE detailed protocol, steps 5–9"
    denaturation = graph.input("rt_denaturation", "65 °C for 10 minutes, then immediate cooling",
                               MaterialKind.CONDITION, source=rt_source)
    priming_mix = graph.product("rt_priming_mix", "TEX-treated RNA with RT and TSO oligos",
                                MaterialKind.MOLECULAR)
    carried_rt = graph.product("carried_rt_primer", "RT primer already in the priming mix",
                               MaterialKind.OLIGO, state=rt_primer.state)
    carried_tso = graph.product("carried_tso", "TSO already in the priming mix",
                                MaterialKind.OLIGO, state=tso.state)
    graph.react("prepare_rt_priming_mix", "Denature and cool RNA with both source oligos",
                StepKind.THERMAL_TREATMENT,
                ((tex_rna, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL),
                 (tso, InputRole.STRUCTURAL), (denaturation, InputRole.CONDITION)),
                (priming_mix, carried_rt, carried_tso), changes_molecule=False, source=rt_source)
    graph.declare_reviewed_scope(("rt_denaturation", "prepare_rt_priming_mix"), rt_source)
    first = graph.product("first_strand", "Random-primed cDNA on a selected capped RNA",
                          MaterialKind.MOLECULAR,
                          state=cap_tag_view("cap", "OH", switched=False), inferred=True)
    graph.react("reverse_transcribe", "Random-primed RT in the same reaction as the TSO",
                StepKind.REVERSE_TRANSCRIPTION,
                ((priming_mix, InputRole.TEMPLATE), (carried_rt, InputRole.STRUCTURAL),
                 (rt, InputRole.CATALYST)), (first,))
    complete = graph.product("complete", "Template-switched cDNA:RNA hybrids carrying the barcoded Read 1 arm",
                             MaterialKind.MOLECULAR, state=cap_tag_view("cap", "OH"), inferred=True)
    graph.react("template_switch", "Copy the carried TSO at the RNA 5′ end",
                StepKind.TEMPLATE_SWITCHING,
                ((first, InputRole.TEMPLATE), (carried_tso, InputRole.STRUCTURAL),
                 (rt, InputRole.CATALYST)), (complete,))
    pool_source = "Batut et al. 2012, Library preparation and sequencing; Batut and Gingeras, steps 12–13."
    other_samples = graph.input("other_rt_products", "Barcoded RNA:cDNA hybrids from parallel RT samples",
                                MaterialKind.MOLECULAR, source=pool_source)
    mixed = graph.product("rt_product_pool", "Pool of separately barcoded RT products",
                          MaterialKind.MOLECULAR, state=complete.state, inferred=True)
    graph.react("pool_rt_products", "Pool the separately barcoded samples immediately after RT",
                StepKind.POOL, ((complete, InputRole.TEMPLATE), (other_samples, InputRole.TEMPLATE)),
                (mixed,), changes_molecule=False, source=pool_source,
                reason="The defining study reports pooled RT products. The detailed protocol's "
                       "qPCR-based normalization is a reference; the study does not report "
                       "its per-sample RNA inputs or contribution measurements.")
    pooling = graph.input("pooling", "RNAClean XP", MaterialKind.SELECTION, source=pool_source)
    pooled = graph.product("pooled", "Purified pool of barcoded cDNA:RNA hybrids",
                           MaterialKind.MOLECULAR, state=mixed.state, inferred=True)
    rt_waste = graph.product("rt_cleanup_waste", "RNAClean XP supernatant and washes",
                             MaterialKind.WASTE)
    graph.react("pool", "Concentrate and purify the pooled RT products",
                StepKind.CLEANUP,
                ((mixed, InputRole.TEMPLATE), (pooling, InputRole.SELECTION)),
                (pooled, rt_waste), changes_molecule=False, source=pool_source)
    graph.discard(rt_waste, "Bead supernatant and ethanol washes are discarded.")
    graph.declare_reviewed_scope((other_samples.id, "pool_rt_products", mixed.id, pooling.id, "pool"), pool_source)
    cap_source = "Batut & Gingeras, Current Protocols Basic Protocol steps 14–21"
    periodate = graph.input("periodate", "Sodium periodate", MaterialKind.MOLECULAR)
    acetate = graph.input("oxidation_buffer", "Sodium acetate pH 4.5; 45 min on ice in the dark", MaterialKind.CONDITION)
    oxidized = graph.product("oxidized", "RNA:cDNA hybrids with oxidized RNA riboses",
                             MaterialKind.MOLECULAR,
                             state=cap_tag_view("Cap ribose aldehydes", "Terminal ribose aldehydes"))
    graph.react("oxidize", "Oxidize cap and terminal ribose diols",
                StepKind.CHEMICAL_CONVERSION,
                ((pooled, InputRole.TEMPLATE), (periodate, InputRole.STRUCTURAL),
                 (acetate, InputRole.CONDITION)), (oxidized,), source=cap_source)
    glycerol = graph.input("periodate_quench_glycerol", "Glycerol for the periodate stop",
                           MaterialKind.MOLECULAR)
    tris = graph.input("periodate_quench_tris", "Tris-HCl pH 8.5", MaterialKind.CONDITION)
    quenched = graph.product("periodate_quenched", "Oxidized hybrids with quenched reaction material",
                             MaterialKind.MOLECULAR, state=oxidized.state)
    graph.react("quench_periodate", "Stop periodate oxidation with glycerol and Tris",
                StepKind.QUENCHING,
                ((oxidized, InputRole.TEMPLATE), (glycerol, InputRole.STRUCTURAL),
                 (tris, InputRole.CONDITION)), (quenched,), source=cap_source)
    oxidation_beads = graph.input("oxidation_cleanup_beads", "RNAClean XP cleanup supplies",
                                  MaterialKind.SELECTION)
    cleaned_oxidized = graph.product("oxidation_recovered", "Recovered aldehyde-bearing hybrids",
                                     MaterialKind.MOLECULAR, state=oxidized.state)
    oxidation_waste = graph.product("oxidation_cleanup_waste",
                                    "Separated supernatant and ethanol wash fractions", MaterialKind.WASTE)
    graph.react("oxidation_cleanup", "Recover oxidized RNA:cDNA hybrids by RNAClean XP",
                StepKind.CLEANUP,
                ((quenched, InputRole.TEMPLATE), (oxidation_beads, InputRole.SELECTION)),
                (cleaned_oxidized, oxidation_waste), source=cap_source)
    graph.discard(oxidation_waste, "The cleanup supernatant and wash fractions leave the preparation.")
    biotin = graph.input("biotin_hydrazide", "Long-arm biotin hydrazide", MaterialKind.MOLECULAR)
    citrate = graph.input("biotinylation_buffer", "Sodium citrate pH 6.0; 14–15 h at room temperature", MaterialKind.CONDITION)
    biotinylated = graph.product("biotinylated", "Hybrids with labeled RNA termini and reaction companions",
                                 MaterialKind.MOLECULAR,
                                 state=cap_tag_view("Biotinylated cap", "Biotinylated terminal ribose"))
    graph.react("biotinylate", "Couple biotin hydrazide to the RNA ribose aldehydes",
                StepKind.CHEMICAL_CONVERSION,
                ((cleaned_oxidized, InputRole.TEMPLATE), (biotin, InputRole.STRUCTURAL),
                 (citrate, InputRole.CONDITION)), (biotinylated,), source=cap_source)
    rnase = graph.input("rnase_i", "RNase I, 37 °C 30–60 min, then 65 °C 5 min",
                        MaterialKind.CATALYST)
    trimmed = graph.product("trimmed", "Trimmed RNA:cDNA hybrids still mixed with RNase I digest products",
                            MaterialKind.MOLECULAR,
                            state=cap_tag_view("Biotinylated cap", "", trimmed=True), inferred=True)
    graph.react("rnase_i_digest", "Digest exposed single-stranded RNA, retaining biotin on protected caps",
                StepKind.DIGESTION,
                ((biotinylated, InputRole.TEMPLATE), (rnase, InputRole.CATALYST)),
                (trimmed,))
    rnase_beads = graph.input("rnase_cleanup_beads", "RNAClean XP cleanup supplies",
                             MaterialKind.SELECTION)
    cleaned_hybrids = graph.product("cleaned_hybrids", "Recovered cap-tagged hybrids for cap trapping",
                                    MaterialKind.MOLECULAR, state=trimmed.state, inferred=True)
    rnase_frag = graph.product("rnase_fragments", "Excluded RNAClean XP supernatant and wash fractions",
                               MaterialKind.WASTE)
    graph.react("rnase_cleanup", "Recover digested hybrids by RNAClean XP before cap trapping",
                StepKind.CLEANUP,
                ((trimmed, InputRole.TEMPLATE), (rnase_beads, InputRole.SELECTION)),
                (cleaned_hybrids, rnase_frag))
    graph.discard(rnase_frag, "Physical cleanup fractions; exact fragment and hybrid recovery open.")
    captrap = graph.input("streptavidin", "tRNA-blocked MPG streptavidin beads; washes with buffers 1–4",
                          MaterialKind.SELECTION)
    captured = graph.product("captured", "bead-bound cap-trapped 5′-complete hybrids",
                             MaterialKind.MOLECULAR, state=cleaned_hybrids.state, inferred=True)
    unbound = graph.product("unbound", "unbiotinylated hybrids and wash supernatants",
                            MaterialKind.WASTE)
    graph.react("cap_trap", "Streptavidin pulldown (cap trapping)", StepKind.AFFINITY_CAPTURE,
                ((cleaned_hybrids, InputRole.TEMPLATE), (captrap, InputRole.SELECTION)),
                (captured, unbound))
    graph.discard(unbound, "the supernatant and washes are discarded")
    naoh = graph.input("naoh", "50 mM NaOH 10 min RT, neutralised with Tris-HCl pH 7.0",
                       MaterialKind.CONDITION)
    released_state = Scene()
    released_state.strand("native_cdna", list(NATIVE_CDNA), label=NATIVE_CDNA.name)
    released = graph.product("released", "eluted 5′-complete cDNA", MaterialKind.MOLECULAR,
                             state=released_state, chemical_state=NATIVE_CDNA)
    beads = graph.product("spent_beads", "streptavidin beads", MaterialKind.WASTE)
    graph.react("release_cdna", "Alkaline elution of cDNA from the beads", StepKind.EXTRACTION,
                ((captured, InputRole.TEMPLATE), (naoh, InputRole.CONDITION)), (released, beads))
    graph.discard(beads, "beads are left on the magnet when the eluate is transferred")
    release_source = "Batut and Gingeras, detailed RAMPAGE protocol, end of cap trapping and steps 36–37"
    cleanup_beads = graph.input("release_cleanup_beads", "AMPure XP for neutralized cDNA eluate",
                                MaterialKind.SELECTION, source=release_source)
    cleaned_cdna = graph.product("cleaned_cdna", "AMPure XP-recovered first-strand cDNA for PCR",
                                 MaterialKind.MOLECULAR, state=released.state,
                                 chemical_state=released.chemical_state)
    cleanup_waste = graph.product("release_cleanup_waste", "AMPure XP cleanup reject fractions",
                                  MaterialKind.WASTE)
    graph.react("cleanup_released_cdna", "Recover released first-strand cDNA by AMPure XP",
                StepKind.CLEANUP,
                ((released, InputRole.TEMPLATE), (cleanup_beads, InputRole.SELECTION)),
                (cleaned_cdna, cleanup_waste), changes_molecule=False, source=release_source)
    graph.discard(cleanup_waste, "The recovered cDNA eluate continues to PCR.")
    graph.declare_reviewed_scope(("release_cleanup_beads", "cleanup_released_cdna"), release_source)
    forward = graph.input("pcr_forward", "rampage_F (P5 + TSO-handle 5′ 15 nt)", MaterialKind.OLIGO,
                          state=Construct([seg("P5", il.P5, "p5"),
                                           seg("TSO handle 5′ part", PCR_F_TAIL_3P, "r1")],
                                          name="rampage_F"))
    reverse = graph.input("pcr_reverse", "rampage_R (P7 + complete SBS8 site)", MaterialKind.OLIGO,
                          state=Construct([seg("P7", il.P7, "p7"), seg("SBS8 site", SBS8, "r2")],
                                          name="rampage_R"))
    pcr_source = "Batut and Gingeras, RAMPAGE detailed protocol, step 37 (PCR amplification)"
    polymerase = graph.input("pcr_polymerase", "Ex Taq HS", MaterialKind.CATALYST, source=pcr_source)
    pcr_buffer = graph.input("pcr_buffer", "Ex Taq buffer", MaterialKind.CONDITION, source=pcr_source)
    dntps = graph.input("pcr_dntps", "PCR dNTP mix", MaterialKind.MOLECULAR, source=pcr_source)
    pcr_reagents = ((forward, InputRole.STRUCTURAL), (reverse, InputRole.STRUCTURAL),
                    (polymerase, InputRole.CATALYST), (pcr_buffer, InputRole.CONDITION),
                    (dntps, InputRole.STRUCTURAL))

    def carried_reagents(suffix, reagents):
        return tuple(
            (graph.product(f"{stock.id}_{suffix}", stock.label,
                           stock.kind, state=stock.state, source=pcr_source), role)
            for stock, role in reagents
        )

    after_f = carried_reagents("after_f", pcr_reagents)
    after_r = carried_reagents("after_r", after_f)
    first_copy_view = Scene()
    first_copy_view.strand("rampage_F copy", list(_SECOND_COPY.template),
                           label="Representative first rampage_F copy")
    copied = graph.product("first_pcr_copy", "Representative rampage_F founding copy",
                           MaterialKind.MOLECULAR, state=first_copy_view,
                           chemical_state=_SECOND_COPY.template, inferred=True)
    graph.react("copy_rampage_f", "INFERRED — extend rampage_F in the source PCR",
                StepKind.EXTENSION, ((cleaned_cdna, InputRole.TEMPLATE), *pcr_reagents),
                (copied, *(stock for stock, _ in after_f)), geometry=_FIRST_COPY, source=pcr_source)
    indexed_strand = _SECOND_COPY.product()
    if not PrimerExtension.matches_reference(indexed_strand, Construct(complement_segments(list(FINAL_LIBRARY)))):
        raise ValueError("The founding copies must preserve the indexed RAMPAGE library")
    paired = graph.product("paired_pcr_copy", "Representative duplex with both copied primer arms",
                           MaterialKind.MOLECULAR, state=FINAL_LIBRARY,
                           chemical_state=indexed_strand, inferred=True)
    graph.react("copy_rampage_r", "INFERRED — extend rampage_R on the first DNA copy",
                StepKind.EXTENSION, ((copied, InputRole.TEMPLATE), *after_f),
                (paired, *(stock for stock, _ in after_r)), geometry=_SECOND_COPY, source=pcr_source)
    graph.declare_reviewed_scope(("copy_rampage_f", "copy_rampage_r", pcr_buffer.id, dntps.id), pcr_source)
    amplified = graph.product("amplified", "amplified RAMPAGE library before size selection",
                              MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
    graph.react("library_pcr", "PCR adds P5/P7; rampage_R completes the SBS8 Read 2 site",
                StepKind.PCR,
                ((paired, InputRole.TEMPLATE), *after_r),
                (amplified,), geometry=PCRGeometry.exact(
                    paired.state, PCRPrimer("rampage_F", RAMPAGE_F),
                    PCRPrimer("rampage_R", RAMPAGE_R),
                    statement="Both sites are present on the representative duplex after the founding copies."))
    size_source = "Batut and Gingeras, RAMPAGE detailed protocol, steps 38–39"
    upper = graph.input("size_selection", "First AMPure XP addition at 0.52×",
                        MaterialKind.SELECTION, source=size_source)
    soluble = graph.product("size_selection_supernatant", "First supernatant enriched for shorter DNA",
                            MaterialKind.MOLECULAR, state=amplified.state)
    larger = graph.product("rejected_large", "Excluded first bead fraction", MaterialKind.WASTE)
    graph.react("size_select_upper", "Remove the first bead fraction and transfer its supernatant",
                StepKind.SELECTION, ((amplified, InputRole.TEMPLATE), (upper, InputRole.SELECTION)),
                (soluble, larger), changes_molecule=False, source=size_source)
    graph.discard(larger, "First bead pellet leaves the preparation.")
    lower = graph.input("size_selection_second_beads", "Bead-enriched AMPure preparation for the second cutoff",
                        MaterialKind.SELECTION, source=size_source)
    library = graph.product("library", FINAL_LIBRARY.name, MaterialKind.LIBRARY,
                            state=soluble.state)
    rejected = graph.product("rejected_sizes", "Second supernatant and wash fractions", MaterialKind.WASTE)
    graph.react("size_select", "Recover the second bead-bound fraction, wash and elute",
                StepKind.SELECTION, ((soluble, InputRole.TEMPLATE), (lower, InputRole.SELECTION)),
                (library, rejected), changes_molecule=False, source=size_source)
    graph.discard(rejected, "Second supernatant and washes leave the preparation.")
    graph.declare_reviewed_scope(("size_select_upper", lower.id), size_source)
    qc_source = ("Batut et al. 2012, Library preparation and sequencing; "
                 "Batut and Gingeras detailed protocol, final QC, PMC4372803 JATS lines 720–724")
    qc_aliquot = graph.product("final_qc_aliquot", "Bioanalyzer aliquot and its serial dilutions",
                              MaterialKind.QC, state=library.state)
    qpcr_aliquot = graph.product("final_qpcr_aliquot", "Separate aliquot for library qPCR",
                                MaterialKind.QC, state=library.state)
    retained = graph.product("sequence_stock", "Production RAMPAGE library", MaterialKind.LIBRARY,
                             state=library.state)
    graph.react("allocate_final_qc", "Reserve analytical aliquots and retain the production library",
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (qc_aliquot, qpcr_aliquot, retained),
                changes_molecule=False, source=qc_source)
    chip = graph.input("qc_chip", "Agilent Bioanalyzer High Sensitivity DNA chip",
                      MaterialKind.CONDITION, source=qc_source)
    measured = graph.product("final_qc_measured", "Assayed library size and preliminary concentration",
                             MaterialKind.QC, state=qc_aliquot.state)
    graph.react("measure_final_library", "Assess undiluted, tenfold and hundredfold Bioanalyzer aliquots",
                StepKind.GENERIC, ((qc_aliquot, InputRole.TEMPLATE), (chip, InputRole.CONDITION)),
                (measured,), changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(measured.id, Disposition.QC, "Separate Bioanalyzer material."))
    quantification = graph.input("library_qpcr_assay",
                                 "INFERRED — SYBR Green qPCR with rampage_F and rampage_R",
                                 MaterialKind.CONDITION, source=qc_source)
    assayed = graph.product("final_qpcr_measured", "Consumed library qPCR aliquot", MaterialKind.QC)
    estimate = graph.product("qpcr_concentration", "Library concentration reported by qPCR",
                             MaterialKind.CONDITION)
    graph.react("quantify_library", "Measure library concentration by qPCR",
                StepKind.GENERIC, ((qpcr_aliquot, InputRole.TEMPLATE), (quantification, InputRole.CONDITION)),
                (assayed, estimate), changes_molecule=False, source=qc_source,
                reason=("The defining article says only that the libraries were quantified by "
                        "quantitative PCR. The detailed protocol prints one qPCR assay, "
                        "CAGEscan-erF/erR (identical to rampage_F/R) with Power SYBR Green, "
                        "for its optional post-RT quantification. Those primers match both "
                        "final-library ends, so the model infers the same assay here. Neither "
                        "source reports the calibration standard for the final library."))
    graph.mark_terminal(Terminal(assayed.id, Disposition.QC, "Separate analytical qPCR reaction."))
    graph.declare_reviewed_scope(("allocate_final_qc", chip.id, "measure_final_library",
                                  quantification.id, "quantify_library", retained.id, estimate.id), qc_source)
    stock = graph.product("normalized_library", "Production library at the reference 10 nM target",
                          MaterialKind.LIBRARY, state=retained.state)
    graph.react("normalize_library", "INFERRED — adjust the retained library to the reference 10 nM target",
                StepKind.GENERIC, ((retained, InputRole.TEMPLATE), (estimate, InputRole.CONDITION)),
                (stock,), changes_molecule=False, source=qc_source,
                reason="The detailed protocol gives the 10 nM target. The study does not report its exact production dilution.")
    acquisition_source = ("Batut et al. 2012, Library preparation and sequencing; "
                          "Batut and Gingeras detailed protocol, PMC4372803 JATS lines 726–734.")
    instrument = graph.input("hiseq", "Illumina HiSeq 2000, selected embryo run GSM883767",
                             MaterialKind.CONDITION, source=acquisition_source)
    loaded = graph.product("loaded_library", "RAMPAGE library presented for paired-end acquisition",
                           MaterialKind.LIBRARY, state=stock.state)
    graph.react("load_library", "Present the library at the platform-specific loading concentration",
                StepKind.GENERIC, ((stock, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope(("normalize_library", stock.id), qc_source)
    graph.declare_reviewed_scope((instrument.id, "load_library", loaded.id), acquisition_source)
    graph.sequence(loaded, SequencingPlan(library=loaded.state,
                                           primers=tuple(SEQ_PRIMERS),
                                           acquired_roles=("Read 1", "Read 2"),
                                           read_lengths=READ_LENGTHS,
                                           deposited_reads=(EMBRYO_DEPOSIT,),
                                           read_uses={"Read 1": "extract_then_include", "Read 2": "extract_then_include"},
                                           limitation="The selected immature-stage HiSeq run acquired paired 101-base reads. "
                                                      "The adult GAIIx run acquired paired 76-base reads. "
                                                      "Read 1 maps the transcript start after inline barcode removal. "
                                                      "Read 2 contributes a primer-derived duplicate key and downstream "
                                                      "coverage for local background correction."))
    graph.declare_reviewed_scope((
        "rna", "tex", "tex_digest_step", "rt_primer", "tso", "reverse_transcriptase",
        "reverse_transcribe", "template_switch", "periodate", "oxidize",
        "oxidation_buffer", "periodate_quench_glycerol", "periodate_quench_tris",
        "quench_periodate", "oxidation_cleanup_beads", "oxidation_cleanup",
        "biotin_hydrazide", "biotinylation_buffer", "biotinylate", "rnase_i", "rnase_i_digest", "rnase_cleanup_beads", "rnase_cleanup", "streptavidin",
        "cap_trap", "naoh", "release_cdna", "pcr_forward", "pcr_reverse", "pcr_polymerase",
        "library_pcr", "size_selection", "size_select", "library"), SOURCE)
    return graph.require_publishable()
