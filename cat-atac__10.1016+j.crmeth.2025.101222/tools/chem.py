"""CAT-ATAC: 10x Multiome with a spiked-in splinted guide-RNA capture primer.

Shevade et al., Cell Reports Methods 5, 101222 (2025), PMC12859477, and its
Document S1 Methods S1. The study adds a 5'-phosphorylated CS1 reverse-transcription
primer, pre-annealed to an LNA splint that also pairs with the 10x Multiome ATAC
gel-bead spacer, to the standard Multiome GEM reaction. The host ATAC and gene-expression
libraries follow the 10x Multiome guide (Methods S1 steps 2, 3, 6 and 7).
"""
from __future__ import annotations

import sys
from dataclasses import replace
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "lib"))
# Standard 10x Multiome components (gel-bead oligos, final ATAC/GEX layouts, catalogue-
# linked cDNA, adaptor and index primers) are reused from the repository's Multiome
# module. Scope: CAT-ATAC Methods S1 steps 2, 3, 6 and 7 delegate nuclei isolation,
# tagmentation, GEM recovery and both host libraries to the 10x Multiome protocol for kit
# 1000283 without naming a guide revision. CG000338 Rev B Appendix p. 80 prints the same
# gel-bead oligos and final ATAC layout used here; under the 2026-12-20 standard-vendor
# rule the parts are drawn as inferred with the kit named. No CAT-ATAC-specific oligo
# comes from that module.
sys.path.insert(0, str(ROOT / "10x-chromium-single-cell-multiome-atac-gene-expression" / "tools"))

import illumina as il
import multiome as MX
import nextera as nx
import rt as rtlib
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from endprep import dA_tailed_scene, repair_and_dA_tail
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (AnnotationSlot, DepositedReadLayout, Disposition, InputRole as R, MaterialKind as K,
                            ProtocolGraph, SequencingPlan, SourceClaim, SourceDiscrepancy,
                            StepKind as S, Terminal)
from protocol_model import role

TITLE = "CAT-ATAC — guide RNA, chromatin and transcriptome from the same nuclei"
NOTES = "01_cat-atac.html"
PAGE_FILE = "cat-atac.html"
ARTICLE = "https://pmc.ncbi.nlm.nih.gov/articles/PMC12859477/"
AUTHORITY = ('Shevade et al., Cell Rep. Methods 5, 101222 (2025), '
             '<a href="https://doi.org/10.1016/j.crmeth.2025.101222">doi:10.1016/j.crmeth.2025.101222</a>; '
             'Key resources table, Methods and Document S1 Methods S1.')
MAIN = "CAT-ATAC published article (PMC12859477), Results and Key resources table"
METHODS = "CAT-ATAC published Methods, library preparation and sequencing (PMC12859477)"
SI = "CAT-ATAC Document S1, Methods S1"
SI_STEP = {n: f"{SI}, step {n}" for n in range(1, 9)}
REV_B = ("10x CG000338 Rev B (Multiome ATAC + Gene Expression), the protocol delegated by "
         "CAT-ATAC Methods S1")
REV_B_SEQ = REV_B + ", Appendix p. 80, Sequences"
INSERT_SOURCE = "CAT-ATAC Methods, gRNA cloning, insert sequence before BsmBI digest"

# ---------------------------------------------------------------- source oligos (verbatim)
CS1 = "GCTTTAAGGCCGGTCCTAGCAA"            # Methods, gRNA cloning
CS1_RC = revcomp(CS1)                      # 3' end of RT primer (oligo 1)
RT_ORDERING = "/5Phos/" + nx.READ1_PRIMER + "N" * 12 + CS1_RC
SPLINT_BASES = "TGACGCTGCCGACGACAGACGCG"
SPLINT_ORDERING = "TGACGCTGCC+G+A+C+G+ACAGACGCG/3Phos/"
TSO_HANDLE = "AAGCAGTGGTATCAACGCAGAG"
R2_TSO = il.TRUSEQ_READ2 + TSO_HANDLE      # oligo 5
PARTIAL_P5 = il.P5[:22]                    # oligo 8
INDEXES = {"6a": "TTCGCAGT", "6b": "CGAGACTA", "6c": "ACAGCTCA",
           "6d": "AAGTGTCG", "6e": "AGTAAACC", "6f": "CCGTTTAG"}
SAMPLE_SHEET_I7 = {k: revcomp(v) for k, v in INDEXES.items()}
CLASHING_ATAC_INDEXES = ("SI-NA-B1", "SI-NA-A5", "SI-NA-B6", "SI-NA-G11", "SI-NA-C11")


def index_primer(which: str) -> str:
    return il.P7 + INDEXES[which] + il.TRUSEQ_READ2


# Guide 1 constant region of the dual-guide insert. The upper-case run begins AGAGC; the
# five lower-case bases GTTTC before it are taken as the scaffold start (inferred).
CONSTANT_START = "GTTTC"
CONSTANT_5 = "AGAGCTAAGCACAAGAGTGCATAGCAAGTTGAAATAAGGCTAGTCCGTTTACAACTTGGCC"
CONSTANT_3 = "GGCCAAGTGGCACCCGAGTCGGGTGC"
INSERT_EXCERPT = "gtttc" + CONSTANT_5 + CS1 + CONSTANT_3 + "TTTTTTT"

# 10x 3' TSO (CG000183/CG000184); the Multiome TSO PN-3000228 is not printed. Oligo 5
# confirms the 22-base handle on the guide cDNA.
TSO_DNA = rtlib.SMART_HANDLE + "ACAT"
assert TSO_DNA.startswith(TSO_HANDLE)

PCR_PRIMER_EXCEPTIONS = {
    "preamp_pcr": "Methods S1 step 6 keeps the 10x Multiome pre-amplification. The guide "
                  "names Pre-Amp Primers PN-2000271 by part number only; CG000338 Rev B, F "
                  "and G print no bases for it, and the part is specific to the Multiome kit.",
}

# ---------------------------------------------------------------- identifiers
CELL = MX.CELL_BARCODE
GUIDE_UMI = feature("cat_atac.guide_umi", "umi", "random")
GUIDE = feature("cat_atac.protospacer", "guide_barcode", "unknown",
                note="Protospacer of the captured guide")
I7_GUIDE = feature("cat_atac.guide_i7", "sample_index", "unknown",
                   note="One of six printed P7-i7-R2 primers")
I7_ATAC = feature("cat_atac.atac_i7", "sample_index", "unknown")


def inf(segment: Segment) -> Segment:
    return replace(segment, inferred=True)


def seg(name, top, tag=None, **kw):
    return Segment(name, top, tag, **kw)


def rna(text: str) -> str:
    return text.replace("T", "U")


# ---------------------------------------------------------------- guide molecules
def bead_atac():
    return [inf(s) for s in MX.ATAC_BEAD.segments]


def rt_primer_parts():
    return [seg("Nextera Read 1, splint-paired 15 nt", nx.READ1_PRIMER[:15], "r1"),
            seg("Nextera Read 1, remaining 18 nt", nx.READ1_PRIMER[15:], "r1"),
            seg("Guide UMI", "N" * 12, "umi", placeholder=True, feature=GUIDE_UMI),
            seg("CS1 complement", CS1_RC, "tso")]


def splint_parts():
    return [seg("Splint Read 1 arm", SPLINT_BASES[:15], "r1",
                note="Bases 11-15 are LNA residues in the ordered oligo"),
            seg("Splint spacer arm", SPLINT_BASES[15:], "cbc")]


def sgrna_parts():
    return [seg("Protospacer", "N" * 20, "cbc", placeholder=True, feature=GUIDE),
            seg("Scaffold start", rna(CONSTANT_START), "insert", inferred=True),
            seg("Constant region", rna(CONSTANT_5), "insert"),
            seg("CS1", rna(CS1), "tso"),
            seg("Constant 3′ end", rna(CONSTANT_3), "insert"),
            seg("U tract", "UUUU", "insert", inferred=True)]


def copied_guide():
    return [seg("Constant region copy", revcomp(CONSTANT_5), "insert"),
            seg("Scaffold start copy", revcomp(CONSTANT_START), "insert", inferred=True),
            seg("Protospacer copy", "n" * 20, "cbc", placeholder=True, feature=GUIDE)]


def tso_parts():
    return [seg("TSO handle", TSO_HANDLE, "tso"),
            seg("TSO linker", TSO_DNA[len(TSO_HANDLE):], "tso", inferred=True),
            seg("rGrGrG", "GGG", "tso", inferred=True)]


def tso_complement():
    return [seg("Untemplated CCC", rtlib.UNTEMPLATED_TAIL, "tso", inferred=True),
            seg("TSO linker copy", revcomp(TSO_DNA[len(TSO_HANDLE):]), "tso", inferred=True),
            seg("TSO handle copy", revcomp(TSO_HANDLE), "tso")]


def capture_strand(stage: str):
    parts = [*bead_atac(), *rt_primer_parts()]
    if stage in ("rt", "ts", "ds"):
        parts += copied_guide()
        parts += tso_complement() if stage in ("ts", "ds") else [tso_complement()[0]]
    return parts


GUIDE_CDNA = Construct(capture_strand("ts"), name="Cell-barcoded guide cDNA")


def add_guide(sc: Scene, stage: str, label: str = "Guide") -> None:
    """Add the representative guide-capture group in one GEM state."""
    if stage == "rna":
        sc.strand("sgRNA", sgrna_parts(), label=label + " RNA")
        return
    if stage == "ds":
        top = capture_strand("ds")
        sc.strand("guide top", top, label=label + " cDNA")
        sc.anneal("guide bottom", complement_segments(top), to="guide top",
                  pair=(top[0].name + "'", top[0].name), label="")
        return
    sealed = stage != "ready"
    if sealed:
        sc.strand("capture", capture_strand(stage), label=label + " capture strand", mod5="bead")
        sc.junction("capture", "10x spacer", rt_primer_parts()[0].name)
        host = "capture"
    else:
        sc.strand("bead oligo", bead_atac(), label="ATAC bead oligo + RT primer", mod5="bead")
        host = "bead oligo"
    sc.anneal("splint", splint_parts(), to=host, pair=("Splint spacer arm", "10x spacer"),
              unpaired=("Splint Read 1 arm",) if not sealed else (), mod3="P",
              label="LNA splint")
    if not sealed:
        sc.anneal("RT primer", rt_primer_parts(), to="splint",
                  pair=("Nextera Read 1, splint-paired 15 nt", "Splint Read 1 arm"),
                  above=True, mod5="P", label="")
        sc.same_line("bead oligo", "RT primer", inner_ends=False)
        primer = "RT primer"
    else:
        primer = "capture"
    guide = sgrna_parts()
    sc.anneal("sgRNA", guide, to=primer, pair=("CS1", "CS1 complement"),
              unpaired=("Constant 3′ end", "U tract"), label=label + " RNA")
    if stage == "ts":
        sc.anneal("TSO", tso_parts(), to="capture", pair=("TSO handle", "TSO handle copy"),
                  label="TSO")
        sc.same_line("sgRNA", "TSO", inner_ends=False)
        sc.mark("TSO", "TSO handle", "template switch oligo")


# ---------------------------------------------------------------- host molecules
GEX_INSERT = "X" * 36


def gex_first_strand(stage: str):
    parts = [inf(s) for s in MX.GEX_BEAD.segments]
    parts.append(seg("cDNA insert", GEX_INSERT, placeholder=True))
    if stage in ("rt",):
        parts.append(tso_complement()[0])
    elif stage in ("ts", "ds"):
        parts += [replace(s) for s in tso_complement()]
    return parts


GEX_CDNA = Construct(gex_first_strand("ts"), name="Cell-barcoded gene-expression cDNA")


def add_gex(sc: Scene, stage: str) -> None:
    mrna = [seg("mRNA 5′ region", GEX_INSERT, placeholder=True),
            seg("Poly(A)-adjacent bases", "NB", placeholder=True),
            seg("Poly(A) tail", "A" * 30)]
    if stage == "rna":
        sc.strand("mRNA", mrna, label="Host mRNA")
        return
    if stage == "ds":
        top = gex_first_strand("ds")
        sc.strand("GEX top", top, label="Host cDNA")
        sc.anneal("GEX bottom", complement_segments(top), to="GEX top",
                  pair=(top[0].name + "'", top[0].name), label="")
        return
    first = gex_first_strand(stage)
    sc.strand("GEX first strand", first, label="Host first-strand cDNA", mod5="bead")
    sc.anneal("mRNA", mrna, to="GEX first strand", pair=("Poly(A) tail", "poly(dT)30"),
              label="Host mRNA")


ATAC_CORE = "X" * (34 - 2 * nx.TAGMENTATION_GAP)


def atac_segments(barcoded: bool):
    gap = nx.TAGMENTATION_GAP
    left = [seg("S5", nx.S5, "s5", inferred=True), seg("left mosaic end", nx.ME, "me", inferred=True)]
    right = [seg("S7", nx.S7, "s7", inferred=True), seg("right mosaic end", nx.ME, "me", inferred=True)]
    core = seg("accessible genomic DNA", ATAC_CORE, placeholder=True)
    top = [*(bead_atac() if barcoded else []), *left,
           seg("left stagger", "X" * gap, placeholder=True), core]
    bottom = [*right, seg("right stagger", "X" * gap, placeholder=True),
              *complement_segments([core])]
    return top, bottom


def atac_filled_top():
    top, bottom = atac_segments(True)
    return [*top, *complement_segments(bottom[:-1])]


ATAC_FILLED = Construct(atac_filled_top(), name="Filled barcoded ATAC fragment")


def add_atac(sc: Scene, stage: str) -> None:
    if stage == "chromatin":
        sc.strand("chromatin", [role("accessible chromatin")], label="Host chromatin")
        return
    if stage == "filled":
        top = atac_filled_top()
        sc.strand("ATAC top", top, label="Host ATAC fragment", mod5="")
        sc.anneal("ATAC bottom", complement_segments(top), to="ATAC top",
                  pair=("accessible genomic DNA'", "accessible genomic DNA"), label="")
        return
    top, bottom = atac_segments(stage == "barcoded")
    sc.strand("ATAC top", top, label="Host ATAC fragment", mod5="bead" if stage == "barcoded" else "")
    sc.anneal("ATAC bottom", bottom, to="ATAC top",
              pair=("accessible genomic DNA'", "accessible genomic DNA"), label="")
    if stage == "barcoded":
        sc.junction("ATAC top", "10x spacer", "S5")


def mixture(atac: str | None, gex: str | None, guide: str | None) -> Scene:
    """Independent molecule classes in one preparation, drawn as separate groups."""
    sc = Scene()
    first = True
    for stage, add in ((guide, add_guide), (atac, add_atac), (gex, add_gex)):
        if stage is None:
            continue
        before = set(sc.strands)
        add(sc, stage)
        if not first:
            new_root = next(name for name in sc.strands if name not in before)
            sc.blank(new_root)
        first = False
    return sc


def cells_state() -> Scene:
    return mixture("chromatin", "rna", "rna")


def transposome() -> Scene:
    sc = Scene()
    s5 = [seg("S5", nx.S5, "s5", inferred=True), seg("mosaic end", nx.ME, "me", inferred=True)]
    sc.strand("S5 adapter", s5, label="INFERRED S5 adapter")
    sc.anneal("S5 ME'", complement_segments([s5[1]]), to="S5 adapter",
              pair=("mosaic end'", "mosaic end"), label="")
    s7 = [seg("S7", nx.S7, "s7", inferred=True), seg("mosaic end", nx.ME, "me", inferred=True)]
    sc.strand("S7 adapter", s7, label="INFERRED S7 adapter")
    sc.anneal("S7 ME'", complement_segments([s7[1]]), to="S7 adapter",
              pair=("mosaic end'", "mosaic end"), label="")
    sc.blank("S7 adapter")
    return sc


def rt_splint_duplex() -> Scene:
    sc = Scene()
    sc.strand("RT primer", rt_primer_parts(), mod5="P", label="RT primer (oligo 1)")
    sc.anneal("splint", splint_parts(), to="RT primer",
              pair=("Splint Read 1 arm", "Nextera Read 1, splint-paired 15 nt"), mod3="P",
              label="LNA splint (oligo 2)")
    return sc


def oligo(name, parts, **kw) -> Scene:
    sc = Scene()
    sc.strand("oligo", parts, label=name, **kw)
    return sc


# ---------------------------------------------------------------- final libraries
def guide_feature_product():
    return [seg("P5", il.P5, "p5", inferred=True), *capture_strand("ts")[1:],
            seg("Read 2 arm copy", revcomp(il.TRUSEQ_READ2), "r2")]


def guide_library_segments():
    return [*guide_feature_product(),
            seg("Guide i7 sample index", "I" * 8, "cbc", placeholder=True, feature=I7_GUIDE),
            seg("P7 copy", il.P7_RC, "p7")]


GUIDE_LIBRARY = Construct(guide_library_segments(), name="CAT-ATAC guide library")
GUIDE_PRIMERS = (sp.NEXTERA["R1"], sp.TRUSEQ["I1"], sp.NEXTERA["I2"], sp.TRUSEQ["R2"])
_problems = sp.verify(GUIDE_LIBRARY, GUIDE_PRIMERS, required_roles=tuple(p.role for p in GUIDE_PRIMERS))
if _problems:
    raise ValueError("CAT-ATAC guide library: " + "; ".join(_problems))

ATAC_LIBRARY = Construct([*atac_filled_top(),
                          seg("ATAC i7 sample index", "I" * 8, "cbc", placeholder=True,
                              feature=I7_ATAC),
                          seg("P7 copy", il.P7_RC, "p7")], name="Host ATAC library")
ATAC_PRIMERS = MX.ATAC_PRIMERS
_problems = sp.verify(ATAC_LIBRARY, ATAC_PRIMERS, required_roles=tuple(p.role for p in ATAC_PRIMERS))
if _problems:
    raise ValueError("CAT-ATAC ATAC library: " + "; ".join(_problems))

POOL_CYCLES = {"Read 1": 151, "Index 1 (i7)": 8, "Index 2 (i5)": 24, "Read 2": 151}
GEX_CYCLES = {"Read 1": 28, "Index 1 (i7)": 10, "Index 2 (i5)": 10, "Read 2": 90}


def pool_state() -> Scene:
    sc = Scene.duplex(list(GUIDE_LIBRARY), label="Guide library")
    bottom = complement_segments(list(ATAC_LIBRARY))
    sc.strand("ATAC library", list(ATAC_LIBRARY), label="Host ATAC library")
    sc.anneal("ATAC library bottom", bottom, to="ATAC library",
              pair=(bottom[0].name, list(ATAC_LIBRARY)[-1].name), label="")
    sc.blank("ATAC library")
    return sc


# ---------------------------------------------------------------- graph
def protocol_graph() -> ProtocolGraph:
    g = ProtocolGraph("CAT-ATAC three-library preparation", authority=AUTHORITY)
    reviewed: dict[str, list[str]] = {}

    def note(source, *ids):
        reviewed.setdefault(source, []).extend(ids)

    def cond(key, label, source):
        m = g.input(key, label, K.CONDITION, source=source)
        note(source, key)
        return m

    def step(key, label, kind, inputs, outputs, source, **kw):
        g.react(key, label, kind, inputs, outputs, source=source, **kw)
        note(source, key)

    def cleanup(key, label, template, state, source, kept_label, selection_label=None, kind=S.CLEANUP):
        beads = g.input(key + "_beads", selection_label or label, K.SELECTION, source=source)
        kept = g.product(key + "_kept", kept_label, K.MOLECULAR, state=state, source=source)
        waste = g.product(key + "_waste", "Removed supernatant, washes or excluded fraction",
                          K.WASTE, source=source)
        step(key, label, kind, ((template, R.TEMPLATE), (beads, R.SELECTION)), (kept, waste),
             source, changes_molecule=False)
        g.discard(waste, "Removed during " + label[0].lower() + label[1:] + ".")
        note(source, beads.id)
        return kept

    def take(key, label, template, kept_label, rest_label, source, state, rest=Disposition.UNRESOLVED,
             rest_reason="Fate of the remaining material is not stated.", amount=None):
        kept = g.product(key + "_taken", kept_label, K.MOLECULAR, state=state, source=source)
        other = g.product(key + "_rest", rest_label, K.MOLECULAR, state=state, source=source)
        inputs = ((template, R.TEMPLATE),)
        if amount:
            inputs += ((cond(key + "_amount", amount, source), R.CONDITION),)
        step(key, label, S.SPLIT, inputs, (kept, other), source, changes_molecule=False)
        g.mark_terminal(Terminal(other.id, rest, rest_reason))
        return kept

    def qc(key, amount, template, source):
        aliquot = g.product(key + "_aliquot", "Fragment-size QC aliquot", K.QC, source=source)
        kept = g.product(key + "_kept", "Library retained after the QC aliquot", K.MOLECULAR,
                         state=template.state, source=source)
        step(key, "Withdraw a fragment-size QC aliquot", S.SPLIT,
             ((template, R.TEMPLATE), (cond(key + "_amount", amount, source), R.CONDITION)),
             (aliquot, kept), source, changes_molecule=False)
        g.mark_terminal(Terminal(aliquot.id, Disposition.QC, "TapeStation aliquot; not returned."))
        return kept

    # ---- cells, nuclei and tagmentation
    cells = g.input("cells", "Perturbed cells expressing CS1 dual-guide RNAs", K.BIOLOGICAL,
                    state=cells_state(), primary=True, source=MAIN)
    note(MAIN, "cells")
    nuclei = g.product("nuclei", "Isolated nuclei", K.BIOLOGICAL, state=cells_state(), source=SI_STEP[2])
    step("extract_nuclei", "Release nuclei carrying chromatin, mRNA and guide RNA", S.EXTRACTION,
         ((cells, R.TEMPLATE), (cond("nuclei_isolation", "10x nuclei isolation for cell lines",
                                     SI_STEP[2]), R.CONDITION)), (nuclei,), SI_STEP[2])
    tn5 = g.input("transposome", "Multiome ATAC transposome (S5/S7 mosaic-end adapters)", K.ADAPTER,
                  state=transposome(), inferred=True, source=REV_B + ", step 1 (ATAC Enzyme B)")
    tn5_cat = g.input("tn5", "Tn5 transposase in the ATAC enzyme", K.CATALYST, source=REV_B)
    note(REV_B, "transposome", "tn5")
    tagged = g.product("tagged_nuclei", "Nuclei carrying tagged chromatin, mRNA and guide RNA",
                       K.MOLECULAR, state=mixture("tagged", "rna", "rna"), inferred=True,
                       source=SI_STEP[3])
    step("tagment", "Tagment accessible chromatin in the nuclei", S.TAGMENTATION,
         ((nuclei, R.TEMPLATE), (tn5, R.STRUCTURAL), (tn5_cat, R.CATALYST)), (tagged,), SI_STEP[3])

    # ---- RT primer and splint
    rt = g.input("rt_primer", "RT primer CS1_12bp UMI (oligo 1)", K.OLIGO,
                 state=oligo("RT primer (oligo 1)", rt_primer_parts(), mod5="P"),
                 chemical_state={"source_ordering": RT_ORDERING}, source=MAIN)
    splint = g.input("splint", "Splint with LNA (oligo 2)", K.OLIGO,
                     state=oligo("LNA splint (oligo 2)", splint_parts(), mod3="P"),
                     chemical_state={"source_ordering": SPLINT_ORDERING,
                                     "LNA_one_based_positions": (11, 12, 13, 14, 15)}, source=MAIN)
    note(MAIN, "rt_primer", "splint")
    duplex = g.product("rt_splint", "RT splint duplex", K.OLIGO, state=rt_splint_duplex(),
                       source=SI_STEP[1])
    step("anneal", "Pre-anneal the RT primer and LNA splint", S.HYBRIDIZATION,
         ((rt, R.TEMPLATE), (splint, R.STRUCTURAL),
          (cond("anneal_conditions", "IDT oligo annealing protocol; stored at −20 °C", SI_STEP[1]),
           R.CONDITION)), (duplex,), SI_STEP[1])

    # ---- GEMs
    beads = g.input("gel_beads", "Single Cell Multiome Gel Beads A", K.MOLECULAR, source=REV_B_SEQ)
    note(REV_B_SEQ, "gel_beads")
    gem_mix = cond("gem_mix", "Per reaction: 49.5 µl barcoding reagent mix, 1.1 µl template switch "
                   "oligo, 1.9 µl reducing agent, 1 µl RT splint duplex (0.5 µM), 7.5 µl barcoding "
                   "enzyme mix and 3 µl Hi-T4 DNA ligase; 64 µl total", SI_STEP[4])
    gems = g.product("gems", "GEMs with nuclei, gel beads and the modified barcoding mix",
                     K.MOLECULAR, state=mixture("tagged", "rna", "rna"), inferred=True, source=SI_STEP[4])
    atac_bead = g.product("atac_bead", "ATAC capture oligo released from the gel bead", K.OLIGO,
                          state=oligo("INFERRED Multiome ATAC bead oligo", bead_atac(), mod5="bead"),
                          inferred=True, source=REV_B_SEQ)
    gex_bead = g.product("gex_bead", "Poly(dT) capture oligo released from the gel bead", K.OLIGO,
                         state=oligo("INFERRED Multiome GEX bead oligo",
                                     [inf(s) for s in MX.GEX_BEAD.segments], mod5="bead"),
                         inferred=True, source=REV_B_SEQ)
    empty = g.product("empty_gems", "Empty or multi-nucleus GEMs", K.MOLECULAR, source=SI_STEP[4])
    step("partition", "Partition the nuclei with gel beads and the modified mix", S.PARTITION,
         ((tagged, R.TEMPLATE), (beads, R.STRUCTURAL), (gem_mix, R.CONDITION)),
         (gems, atac_bead, gex_bead, empty), SI_STEP[4], changes_molecule=False)
    g.mark_terminal(Terminal(empty.id, Disposition.UNRESOLVED,
                             "Recovered with the rest; excluded computationally."))

    ready = g.product("capture_ready", "Bead oligo, splint, RT primer and guide RNA assembled",
                      K.MOLECULAR, state=mixture("tagged", "rna", "ready"), inferred=True,
                      source=MAIN + ", Figure 1A step 1")
    first25 = cond("first25", "25 °C for 30 min", SI_STEP[5])
    step("assemble_capture", "The splint joins the RT primer to the bead spacer; the primer binds CS1",
         S.HYBRIDIZATION, ((gems, R.TEMPLATE), (duplex, R.STRUCTURAL), (atac_bead, R.STRUCTURAL)),
         (ready,), MAIN + ", Figure 1A step 1")
    hi_t4 = g.input("hi_t4", "Hi-T4 DNA ligase (NEB M2622S)", K.CATALYST, source=SI_STEP[4])
    note(SI_STEP[4], "hi_t4")
    sealed = g.product("ligated", "Bead-joined RT primer and bead-joined ATAC fragments",
                       K.MOLECULAR, state=mixture("barcoded", "rna", "sealed"), inferred=True,
                       source=MAIN)
    step("ligate25", "Ligate the RT primer and ATAC fragments to the bead oligo before RT",
         S.NICK_SEALING, ((ready, R.TEMPLATE), (hi_t4, R.CATALYST), (first25, R.CONDITION)),
         (sealed,), MAIN,
         reason="The splint makes the RT-primer join a sealed nick. The paper states that the "
                "ATAC fragments are ligated to the bead oligos in this first step; the 10x "
                "reagent that bridges that join is not disclosed.")
    enzyme = g.input("barcoding_enzyme", "Barcoding enzyme mix (reverse transcriptase)", K.CATALYST,
                     source=SI_STEP[4])
    tso = g.input("tso", "Template switch oligo", K.OLIGO,
                  state=oligo("INFERRED template switch oligo", tso_parts()), inferred=True,
                  source=SI_STEP[4] + "; bases from the 10x 3′ TSO, handle confirmed by oligo 5")
    note(SI_STEP[4], "barcoding_enzyme", "tso")
    first = g.product("first_strands", "First-strand guide and host cDNA", K.MOLECULAR,
                      state=mixture("barcoded", "rt", "rt"), inferred=True, source=MAIN)
    step("rt53", "Reverse-transcribe guide RNA and mRNA", S.REVERSE_TRANSCRIPTION,
         ((sealed, R.TEMPLATE), (gex_bead, R.STRUCTURAL), (enzyme, R.CATALYST),
          (cond("rt_conditions", "53 °C for 45 min", SI_STEP[5]), R.CONDITION)), (first,), MAIN)
    switched = g.product("switched", "Template-switched guide and host cDNA", K.MOLECULAR,
                         state=mixture("barcoded", "ts", "ts"), inferred=True, source=MAIN)
    step("template_switch", "Template-switch at the copied 5′ ends", S.TEMPLATE_SWITCHING,
         ((first, R.TEMPLATE), (tso, R.STRUCTURAL), (enzyme, R.CATALYST)), (switched,), MAIN)
    held = g.product("post_rt", "GEM products after the final ligase window", K.MOLECULAR,
                     state=switched.state, inferred=True, source=SI_STEP[5])
    step("post25", "Keep the ligase active after reverse transcription", S.GENERIC,
         ((switched, R.TEMPLATE), (cond("post25_conditions", "25 °C for 30 min, then 4 °C hold",
                                        SI_STEP[5]), R.CONDITION)), (held,), SI_STEP[5],
         changes_molecule=False)
    quenched = g.product("quenched", "Quenched GEM reaction", K.MOLECULAR, state=held.state,
                         inferred=True, source=SI_STEP[6])
    step("quench", "Stop the GEM reaction", S.QUENCHING,
         ((held, R.TEMPLATE), (cond("quenching_agent", "Multiome Quenching Agent", REV_B), R.CONDITION)),
         (quenched,), SI_STEP[6])
    aqueous = cleanup("recover", "Break the emulsion and keep the aqueous phase", quenched,
                      held.state, SI_STEP[6], "Aqueous GEM products", "Recovery Agent")
    silane = cleanup("silane", "Purify the products on silane beads", aqueous, held.state,
                     SI_STEP[6], "Silane-purified GEM products", "Dynabeads MyOne SILANE cleanup mix")
    spri = cleanup("modified_spri", "Retain single-stranded guide cDNA with more beads", silane,
                   held.state, SI_STEP[6], "GEM products including single-stranded guide cDNA",
                   "3.2× SPRIselect (160 µl) with 1.8× isopropanol (90 µl), replacing 1.8× beads")

    # ---- shared pre-amplification
    pre_stock = g.input("preamp_primers", "Pre-Amp Primers PN-2000271", K.MOLECULAR, source=REV_B)
    pre_a = g.product("preamp_primer_a", "Pre-Amp primer at one end (bases not printed)", K.OLIGO,
                      source=REV_B)
    pre_b = g.product("preamp_primer_b", "Pre-Amp primer at the other end (bases not printed)",
                      K.OLIGO, source=REV_B)
    step("preamp_primer_components", "Identify the primer contributions of the Pre-Amp stock",
         S.GENERIC, ((pre_stock, R.TEMPLATE),), (pre_a, pre_b), REV_B, changes_molecule=False)
    pre_mix = g.input("preamp_mix", "Pre-Amp Mix", K.CATALYST, source=REV_B)
    note(REV_B, "preamp_primers", "preamp_mix")
    filled = g.product("preamp_filled", "Gap-filled ATAC fragments with the cDNA", K.MOLECULAR,
                       state=mixture("filled", "ts", "ts"), inferred=True, source=REV_B)
    step("preamp_fill", "INFERRED — fill the ATAC gaps at the start of pre-amplification",
         S.EXTENSION, ((spri, R.TEMPLATE), (pre_mix, R.CATALYST),
                       (cond("preamp_hold", "72 °C for 5 min", REV_B + ", step 4.1"), R.CONDITION)),
         (filled,), REV_B + ", step 4.1")
    preamp = g.product("preamp", "Pre-amplified ATAC, guide and host cDNA", K.MOLECULAR,
                       state=mixture("filled", "ds", "ds"), inferred=True, source=REV_B)
    step("preamp_pcr", "INFERRED — co-amplify the three molecule classes", S.PCR,
         ((filled, R.TEMPLATE), (pre_a, R.STRUCTURAL), (pre_b, R.STRUCTURAL),
          (cond("preamp_program", "7 cycles (Multiome pre-amplification program)", REV_B + ", step 4.1"),
           R.CONDITION)), (preamp,), REV_B + ", step 4.1",
         geometry=PCRGeometry.unavailable(filled.state, reason=PCR_PRIMER_EXCEPTIONS["preamp_pcr"]))
    pre_clean = cleanup("preamp_cleanup", "Purify the pre-amplified products", preamp, preamp.state,
                        REV_B + ", step 4.3", "Purified pre-amplified products", "SPRIselect")
    split_source = REV_B + ", step 4.3 allocation; " + SI_STEP[8]
    atac_in = g.product("atac_input", "ATAC library input", K.MOLECULAR,
                        state=preamp.state, source=split_source)
    cdna_in = g.product("cdna_input", "cDNA amplification input", K.MOLECULAR,
                        state=preamp.state, source=split_source)
    crispr_in = g.product("crispr_input", "Guide library input", K.MOLECULAR,
                          state=preamp.state, source=split_source)
    reserve = g.product("preamp_reserve", "Remaining pre-amplified product", K.MOLECULAR,
                        state=preamp.state, source=split_source)
    step("preamp_split", "Allocate pre-amplified product to the three libraries", S.SPLIT,
         ((pre_clean, R.TEMPLATE),
          (cond("preamp_allocation", "40 µl to ATAC, 35 µl to cDNA amplification, 40 µl of the "
                "remainder to the guide library; the rest stored", split_source), R.CONDITION)),
         (atac_in, cdna_in, crispr_in, reserve), split_source,
         changes_molecule=False)
    g.mark_terminal(Terminal(reserve.id, Disposition.STORED, "Stored at −20 °C."))

    # ---- guide library
    guide_ds = mixture("filled", None, "ds")
    diluted = g.product("crispr_diluted", "Diluted guide-library input", K.MOLECULAR,
                        state=crispr_in.state, source=SI_STEP[8])
    step("dilute_capture", "Dilute the guide-library aliquot", S.GENERIC,
         ((crispr_in, R.TEMPLATE), (cond("eb60", "Add 60 µl EB to 40 µl", SI_STEP[8]), R.CONDITION)),
         (diluted,), SI_STEP[8], changes_molecule=False)
    first_sn = g.product("capture_first_sn", "Supernatant with short guide cDNA and ATAC fragments",
                         K.MOLECULAR, state=guide_ds, source=SI_STEP[8])
    large = g.product("capture_large", "Bead-bound large cDNA", K.WASTE, source=SI_STEP[8])
    first_beads = g.input("capture_first_beads", "First 60 µl SPRI addition (0.6×)", K.SELECTION,
                          source=SI_STEP[8])
    note(SI_STEP[8], "capture_first_beads")
    step("capture_first_cut", "Remove the large cDNA on the first bead cut", S.SELECTION,
         ((diluted, R.TEMPLATE), (first_beads, R.SELECTION)), (first_sn, large), SI_STEP[8],
         changes_molecule=False)
    g.discard(large, "Removed from the guide branch; the gene-expression library uses its own aliquot.")
    selected = cleanup("capture_second_cut", "Recover short products on the second bead cut",
                       first_sn, guide_ds, SI_STEP[8], "Size-selected short products",
                       "Second 40 µl SPRI addition (1.0× total)", kind=S.SELECTION)
    feature_in = take("feature_input", "Take the Feature PCR template", selected, "Feature PCR template",
                      "Remaining size-selected material", SI_STEP[8], guide_ds,
                      amount="5 µl into a 100 µl reaction")
    kapa_note = "Kapa HiFi HotStart ReadyMix (KK2601), 50 µl per 100 µl"
    oligo8 = g.input("oligo8", "Partial P5 forward (oligo 8)", K.OLIGO,
                     state=oligo("Partial P5 forward (oligo 8)", [seg("Partial P5", PARTIAL_P5, "p5")]),
                     source=MAIN)
    oligo5 = g.input("oligo5", "R2-TSO primer (oligo 5)", K.OLIGO,
                     state=oligo("R2-TSO primer (oligo 5)", [seg("Read 2 tail", il.TRUSEQ_READ2, "r2"),
                                                           seg("TSO handle", TSO_HANDLE, "tso")]),
                     source=MAIN)
    kapa1 = g.input("kapa_feature", kapa_note, K.CATALYST, source=SI_STEP[8])
    note(MAIN, "oligo8", "oligo5")
    note(SI_STEP[8], "kapa_feature")
    feature_product = g.product("feature_pcr_product", "Guide amplicon with P5 and the Read 2 arm",
                                K.MOLECULAR, state=Scene.duplex(guide_feature_product(),
                                                                label="Guide amplicon"),
                                source=SI_STEP[8])
    template = Construct(capture_strand("ds"), name="Pre-amplified guide cDNA")
    step("feature_pcr", "Add the Read 2 arm at the template-switch end", S.PCR,
         ((feature_in, R.TEMPLATE), (oligo8, R.STRUCTURAL), (oligo5, R.STRUCTURAL), (kapa1, R.CATALYST),
          (cond("feature_program", "98 °C 45 s; 10 cycles of 98 °C 20 s, 58 °C 5 s, 72 °C 5 s; "
                "72 °C 1 min", SI_STEP[8]), R.CONDITION)), (feature_product,), SI_STEP[8],
         geometry=PCRGeometry.exact(template, PCRPrimer("Partial P5 (oligo 8)", PARTIAL_P5),
                                    PCRPrimer("R2-TSO (oligo 5)", R2_TSO, len(TSO_HANDLE)),
                                    statement="Oligo 8 is the first 22 bases of the bead P5; the "
                                              "3′ 22 bases of oligo 5 match the template-switch "
                                              "handle. Only the guide cDNA carries both sites."))
    f_qc = qc("feature_qc", "2 µl on TapeStation D1000 HS", feature_product, SI_STEP[8])
    f_clean = cleanup("feature_cleanup", "Purify the guide amplicon", f_qc, feature_product.state,
                      SI_STEP[8], "Purified guide amplicon", "0.8×–0.9× SPRI")
    f_post = qc("feature_post_qc", "TapeStation D1000 HS confirmation", f_clean, SI_STEP[8])
    index_in = take("index_input", "Take the Sample Index PCR template", f_post, "Sample Index PCR template",
                    "Remaining guide amplicon", SI_STEP[8], feature_product.state,
                    amount="5 µl into a 100 µl reaction")
    oligo6 = g.input("oligo6", "P7-i7-R2 primer (oligo 6a–f)", K.OLIGO,
                     state=oligo("P7-i7-R2 primer family (oligo 6a–f)",
                                 [seg("P7", il.P7, "p7"),
                                  seg("Printed i7 choice", "N" * 8, "cbc", placeholder=True,
                                      feature=I7_GUIDE),
                                  seg("Read 2 arm", il.TRUSEQ_READ2, "r2")]),
                     chemical_state={"source_choices": {k: index_primer(k) for k in INDEXES}},
                     source=MAIN)
    kapa2 = g.input("kapa_index", kapa_note, K.CATALYST, source=SI_STEP[8])
    note(MAIN, "oligo6")
    note(SI_STEP[8], "kapa_index")
    indexed = g.product("index_pcr_product", "Indexed guide library", K.MOLECULAR,
                        state=Scene.duplex(list(GUIDE_LIBRARY), label="Guide library"),
                        source=SI_STEP[8])
    step("index_pcr", "Add the i7 sample index and P7", S.PCR,
         ((index_in, R.TEMPLATE), (oligo8, R.STRUCTURAL), (oligo6, R.STRUCTURAL), (kapa2, R.CATALYST),
          (cond("index_program", "98 °C 45 s; 9 cycles of 98 °C 20 s, 60 °C 30 s, 72 °C 20 s; "
                "72 °C 1 min", SI_STEP[8]), R.CONDITION)), (indexed,), SI_STEP[8],
         geometry=PCRGeometry.exact(Construct(guide_feature_product(), name="Guide amplicon"),
                                    PCRPrimer("Partial P5 (oligo 8)", PARTIAL_P5),
                                    PCRPrimer("P7-i7-R2 (oligo 6)", index_primer("6a"),
                                              len(il.TRUSEQ_READ2)),
                                    statement="The Read 2 arm of each oligo 6 primer anneals to "
                                              "the arm added by oligo 5; 6a is shown, and the six "
                                              "printed primers differ only in the i7 window."))
    i_qc = qc("index_qc", "1 µl on TapeStation D1000", indexed, SI_STEP[8])
    sn = g.product("index_first_sn", "Supernatant retained from the first bead cut", K.MOLECULAR,
                   state=indexed.state, source=SI_STEP[8])
    big = g.product("index_first_beads_fraction", "Excluded first bead fraction", K.WASTE,
                    source=SI_STEP[8])
    cut1 = g.input("index_first_beads", "0.7× SPRI (first cut)", K.SELECTION, source=SI_STEP[8])
    note(SI_STEP[8], "index_first_beads")
    step("index_first_cut", "Keep the supernatant of the first bead cut", S.SELECTION,
         ((i_qc, R.TEMPLATE), (cut1, R.SELECTION)), (sn, big), SI_STEP[8], changes_molecule=False)
    g.discard(big, "Large products are excluded.")
    i_clean = cleanup("index_second_cut", "Recover the indexed library on the second bead cut", sn,
                      indexed.state, SI_STEP[8], "Size-selected guide library",
                      "0.8× SPRI (second cut)", kind=S.SELECTION)
    i_post = qc("index_post_qc", "1 µl on TapeStation D1000", i_clean, SI_STEP[8])
    guide_pool = take("crispr_pool_input", "Take the guide library for the ATAC pool", i_post,
                      "Guide library aliquot for the pool", "Remaining guide library",
                      METHODS, indexed.state)

    # ---- host ATAC library (10x Multiome, Methods S1 step 7)
    atac_src = REV_B + ", steps 5.1–5.2"
    primer_b = g.input("atac_primer_b", "SI-PCR Primer B", K.OLIGO,
                       state=oligo("SI-PCR Primer B", [seg("SI-PCR Primer B", MX.SI_PCR_PRIMER_B, "p5",
                                                          inferred=True)]),
                       inferred=True, source=atac_src + "; bases printed for PN-2000128 in 10x CG000168 Rev A")
    index_n = g.input("atac_index_n", "Single Index Kit N Set A well", K.OLIGO,
                      state=oligo("INFERRED Single Index N Set A i7 primer family",
                                  [inf(s) for s in MX.ATAC_N_I7.segments]),
                      inferred=True, source=atac_src + "; " + MX.ATAC_PRIMER_SOURCE)
    amp = g.input("atac_amp_mix", "Amp Mix", K.CATALYST, source=atac_src)
    note(atac_src, "atac_primer_b", "atac_index_n", "atac_amp_mix")
    atac_pcr = g.product("atac_pcr_product", "Indexed host ATAC library", K.MOLECULAR,
                         state=Scene.duplex(list(ATAC_LIBRARY), label="Host ATAC library"),
                         inferred=True, source=atac_src)
    step("atac_index_pcr", "INFERRED — add the ATAC i7 sample index and P7", S.PCR,
         ((atac_in, R.TEMPLATE), (primer_b, R.STRUCTURAL), (index_n, R.STRUCTURAL), (amp, R.CATALYST),
          (cond("atac_program", "Multiome ATAC Sample Index PCR program", atac_src), R.CONDITION)),
         (atac_pcr,), atac_src,
         geometry=PCRGeometry.exact(ATAC_FILLED, PCRPrimer("SI-PCR Primer B", MX.SI_PCR_PRIMER_B,
                                                           inferred=True),
                                    PCRPrimer("N Set A i7 primer", MX.ATAC_N_I7.top(), len(nx.S7),
                                              inferred=True),
                                    statement="SI-PCR Primer B matches the bead P5; the N Set A "
                                              "primer's S7 arm anneals to the copied S7 end of "
                                              "the gap-filled fragment."))
    atac_sn = g.product("atac_first_sn", "ATAC supernatant from the first bead cut", K.MOLECULAR,
                        state=atac_pcr.state, source=atac_src)
    atac_big = g.product("atac_first_fraction", "Excluded first bead fraction", K.WASTE, source=atac_src)
    atac_cut1 = g.input("atac_first_beads", "SPRIselect, first cut", K.SELECTION, source=atac_src)
    note(atac_src, "atac_first_beads")
    step("atac_first_cut", "Keep the ATAC supernatant of the first bead cut", S.SELECTION,
         ((atac_pcr, R.TEMPLATE), (atac_cut1, R.SELECTION)), (atac_sn, atac_big), atac_src,
         changes_molecule=False)
    g.discard(atac_big, "Large products are excluded.")
    atac_done = cleanup("atac_second_cut", "Recover the ATAC library on the second bead cut", atac_sn,
                        atac_pcr.state, atac_src, "Size-selected host ATAC library",
                        "SPRIselect, second cut", kind=S.SELECTION)
    atac_pool = take("atac_pool_input", "Take the ATAC library for the pool", atac_done,
                     "ATAC library aliquot for the pool", "Remaining ATAC library", METHODS,
                     atac_pcr.state)
    pool = g.product("atac_crispr_library", "Pooled ATAC and guide libraries", K.LIBRARY,
                     state=pool_state(), source=METHODS)
    step("pool_atac_crispr", "Pool the guide library with the ATAC library", S.POOL,
         ((guide_pool, R.TEMPLATE), (atac_pool, R.TEMPLATE),
          (cond("pool_ratio", "ATAC to guide library at 5:1", METHODS), R.CONDITION)), (pool,), METHODS)
    g.sequence(pool, SequencingPlan(
        library=GUIDE_LIBRARY, primers=GUIDE_PRIMERS, acquired_roles=tuple(POOL_CYCLES),
        read_lengths=POOL_CYCLES,
        read_uses={"Read 1": "extract", "Index 1 (i7)": "demultiplex",
                   "Index 2 (i5)": "extract", "Read 2": "extract"},
        deposited_reads=(DepositedReadLayout(
            "SRR32265760", (("Stored field 1", 100), ("Stored field 2", 24), ("Stored field 3", 100)),
            "https://www.ncbi.nlm.nih.gov/sra/SRR32265760"),),
        limitation="The published NovaSeq X run of the 5:1 ATAC and guide pool used 151/8/24/151 "
                   "cycles; Methods S1 recommends 100/8/24/100 and at least 75 Read 2 cycles to "
                   "cross the protospacer. The primer sites are drawn on the guide library; the "
                   "ATAC library in the same pool uses the Nextera primers on both reads. The "
                   "deposited ATAC run SRR32265760 (GSM8780558) stores fields of 100, 24 and 100 "
                   "bases without assigning roles. The basis of the 5:1 ratio and the index used "
                   "for each sample are not stated."))
    note(METHODS, "atac_crispr_library")

    # ---- host gene-expression library (10x Multiome, Methods S1 step 7)
    gex_src = REV_B + ", steps 6–7"
    cf = g.input("cdna_forward", "cDNA primer, partial Read 1", K.OLIGO,
                 state=oligo("cDNA partial Read 1 primer", [inf(s) for s in MX.CDNA_FORWARD.segments]),
                 inferred=True, source=MX.CDNA_PRIMER_SOURCE)
    cr = g.input("cdna_reverse", "cDNA primer, template-switch handle", K.OLIGO,
                 state=oligo("cDNA non-poly(dT) primer", [inf(s) for s in MX.CDNA_REVERSE.segments]),
                 inferred=True, source=MX.CDNA_PRIMER_SOURCE)
    camp = g.input("cdna_amp_mix", "Amp Mix", K.CATALYST, source=gex_src)
    note(gex_src, "cdna_forward", "cdna_reverse", "cdna_amp_mix")
    cdna = g.product("cdna", "Amplified host cDNA", K.MOLECULAR,
                     state=Scene.duplex(list(GEX_CDNA), label="Host cDNA"), inferred=True, source=gex_src)
    step("cdna_amplification", "INFERRED — amplify the barcoded host cDNA", S.PCR,
         ((cdna_in, R.TEMPLATE), (cf, R.STRUCTURAL), (cr, R.STRUCTURAL), (camp, R.CATALYST),
          (cond("cdna_program", "Multiome cDNA amplification program", gex_src), R.CONDITION)),
         (cdna,), gex_src,
         geometry=PCRGeometry.exact(GEX_CDNA, PCRPrimer("cDNA partial Read 1", MX.CDNA_FORWARD.top(),
                                                        inferred=True),
                                    PCRPrimer("cDNA TSO-handle primer", MX.CDNA_REVERSE.top(),
                                              inferred=True),
                                    statement="Both catalogue-linked cDNA primers (" +
                                              MX.CDNA_PRIMER_SOURCE + ") match the bead Read 1 "
                                              "arm and the copied template-switch handle."))
    cdna_clean = cleanup("cdna_cleanup", "Purify the amplified cDNA", cdna, cdna.state, gex_src,
                         "Purified host cDNA", "0.6× SPRIselect")
    frag_in = take("gex_input", "Use part of the cDNA for the gene-expression library", cdna_clean,
                   "cDNA for fragmentation", "Remaining cDNA", gex_src, cdna.state)
    fragment = Construct([*gex_first_strand("ts")[:6]], name="Barcode-retaining cDNA fragment")
    prepared = dA_tailed_scene(repair_and_dA_tail(fragment, inferred=True), "INFERRED end-prepared cDNA")
    frag_enz = g.input("fragmentation_enzyme", "Fragmentation enzyme and buffer", K.CATALYST, source=gex_src)
    note(gex_src, "fragmentation_enzyme")
    tailed = g.product("gex_tailed", "Fragmented, end-repaired, A-tailed cDNA", K.MOLECULAR,
                       state=prepared, inferred=True, source=gex_src)
    step("gex_fragment", "INFERRED — fragment, repair and A-tail the cDNA", S.FRAGMENTATION,
         ((frag_in, R.TEMPLATE), (frag_enz, R.CATALYST)), (tailed,), gex_src)
    gsn = g.product("gex_pre_sn", "Supernatant from the first bead cut", K.MOLECULAR,
                    state=prepared, source=gex_src)
    gbig = g.product("gex_pre_big", "Excluded first bead fraction", K.WASTE, source=gex_src)
    gcut1 = g.input("gex_pre_beads", "SPRIselect, first cut", K.SELECTION, source=gex_src)
    note(gex_src, "gex_pre_beads")
    step("gex_pre_first_cut", "Keep the supernatant of the first bead cut", S.SELECTION,
         ((tailed, R.TEMPLATE), (gcut1, R.SELECTION)), (gsn, gbig), gex_src, changes_molecule=False)
    g.discard(gbig, "Large fragments are excluded.")
    gsel = cleanup("gex_pre_second_cut", "Recover fragments on the second bead cut", gsn, prepared,
                   gex_src, "Size-selected end-prepared cDNA", "SPRIselect, second cut", kind=S.SELECTION)
    adaptor = g.input("gex_adaptor", "Adaptor Oligos", K.ADAPTER, state=MX.gex_adapter_stock(),
                      inferred=True, source=MX.GEX_ADAPTER_SOURCE)
    ligase = g.input("gex_ligase", "DNA ligase", K.CATALYST, source=gex_src)
    note(gex_src, "gex_adaptor", "gex_ligase")
    geometry, sealed_gex, reference = MX.gex_ligation(prepared, adaptor.state)
    adapted = g.product("gex_adapted", "Adaptor-ligated cDNA", K.MOLECULAR, state=sealed_gex,
                        chemical_state=reference, inferred=True, source=MX.GEX_ADAPTER_SOURCE)
    step("gex_ligate", "INFERRED — ligate the Read 2 adaptor", S.LIGATION,
         ((gsel, R.TEMPLATE), (adaptor, R.STRUCTURAL), (ligase, R.CATALYST)), (adapted,), gex_src,
         geometry=geometry)
    gclean = cleanup("gex_post_ligation", "Purify the adaptor-ligated cDNA", adapted, sealed_gex,
                     gex_src, "Adaptor-ligated cDNA", "SPRIselect")
    tt = g.input("gex_tt_well", "One Dual Index Kit TT Set A well", K.MOLECULAR, source=MX.TT_PRIMER_SOURCE)
    tt5 = g.product("gex_tt_i5", "TT Set A i5 primer", K.OLIGO,
                    state=oligo("INFERRED TT i5 primer", [inf(s) for s in MX.GEX_TT_I5.segments]),
                    inferred=True, source=MX.TT_PRIMER_SOURCE)
    tt7 = g.product("gex_tt_i7", "TT Set A i7 primer", K.OLIGO,
                    state=oligo("INFERRED TT i7 primer", [inf(s) for s in MX.GEX_TT_I7.segments]),
                    inferred=True, source=MX.TT_PRIMER_SOURCE)
    step("gex_tt_components", "Identify the two primers in the index well", S.GENERIC,
         ((tt, R.TEMPLATE),), (tt5, tt7), MX.TT_PRIMER_SOURCE, changes_molecule=False)
    note(MX.TT_PRIMER_SOURCE, "gex_tt_well")
    gpol = g.input("gex_pcr_mix", "Amp Mix", K.CATALYST, source=gex_src)
    note(gex_src, "gex_pcr_mix")
    gindexed = g.product("gex_indexed", "Indexed host gene-expression library", K.MOLECULAR,
                         state=Scene.duplex(list(MX.GEX), label="Host GEX library"), inferred=True,
                         source=gex_src)
    step("gex_index_pcr", "INFERRED — add both sample indexes, P5 and P7", S.PCR,
         ((gclean, R.TEMPLATE), (tt5, R.STRUCTURAL), (tt7, R.STRUCTURAL), (gpol, R.CATALYST)),
         (gindexed,), gex_src, geometry=MX.gex_index_geometry(reference))
    gsn2 = g.product("gex_post_sn", "Supernatant from the first bead cut", K.MOLECULAR,
                     state=gindexed.state, source=gex_src)
    gbig2 = g.product("gex_post_big", "Excluded first bead fraction", K.WASTE, source=gex_src)
    gcut2 = g.input("gex_post_beads", "SPRIselect, first cut", K.SELECTION, source=gex_src)
    note(gex_src, "gex_post_beads")
    step("gex_post_first_cut", "Keep the supernatant of the first bead cut", S.SELECTION,
         ((gindexed, R.TEMPLATE), (gcut2, R.SELECTION)), (gsn2, gbig2), gex_src, changes_molecule=False)
    g.discard(gbig2, "Large products are excluded.")
    glib = g.product("gex_library", "Host gene-expression library", K.LIBRARY, state=gindexed.state,
                     inferred=True, source=gex_src)
    gwaste = g.product("gex_post_second_waste", "Second-cut supernatant and washes", K.WASTE, source=gex_src)
    gcut3 = g.input("gex_post_beads2", "SPRIselect, second cut", K.SELECTION, source=gex_src)
    note(gex_src, "gex_post_beads2")
    step("gex_post_second_cut", "Recover the library on the second bead cut", S.SELECTION,
         ((gsn2, R.TEMPLATE), (gcut3, R.SELECTION)), (glib, gwaste), gex_src, changes_molecule=False)
    g.discard(gwaste, "Removed while the library is recovered.")
    g.sequence(glib, SequencingPlan(
        library=MX.GEX, primers=MX.GEX_PRIMERS, acquired_roles=tuple(GEX_CYCLES),
        read_lengths=GEX_CYCLES,
        read_uses={"Read 1": "extract", "Index 1 (i7)": "demultiplex",
                   "Index 2 (i5)": "demultiplex", "Read 2": "include"},
        deposited_reads=(DepositedReadLayout(
            "SRR32265752", (("Stored field 1", 101), ("Stored field 2", 101)),
            "https://www.ncbi.nlm.nih.gov/sra/SRR32265752"),),
        limitation="The gene-expression library was sequenced separately on NovaSeq X at "
                   "28/10/10/90 cycles. The deposited run SRR32265752 (GSM8780566) stores two "
                   "101-base fields without assigning roles."))
    note(METHODS, "gex_library")

    g.annotate(SourceDiscrepancy(
        "gex_indexed", "CG000338 Rev B omits four P5 bases in its gene-expression layout",
        (SourceClaim("CG000338 Rev B, Appendix p. 80, Gene Expression Library",
                     "The 5′ P5 arm is printed as AATGATACGGCGACCACCGAGATCT before the N10 i5 index."),
         SourceClaim("CG000338 Rev B, Appendix p. 80, ATAC gel bead and library; "
                     "Rev F/G, Appendix pp. 80–81, Gene Expression Library",
                     "The P5 arm is printed as AATGATACGGCGACCACCGAGATCTACAC before the index or barcode.")),
        "The gene-expression construct uses the full P5 arm ending ACAC, as printed in Rev F/G.",
        "Rev B's own ATAC layout and later guide revisions agree on the full P5 arm; the TT Set A "
        "i5 primer and the canonical Illumina P5 agree as well.",
        "Whether Rev B's shortened gene-expression line was a diagram error or a reagent "
        "variant is not stated by 10x.", slot=AnnotationSlot.SEQUENCING))
    for source, ids in reviewed.items():
        g.declare_reviewed_scope(ids, source)
    return g


# ---------------------------------------------------------------- page
INTRO = ("CAT-ATAC adds guide-RNA capture to the 10x Multiome assay. A phosphorylated RT primer "
         "carries Nextera Read 1, a 12-base UMI and the complement of capture sequence 1 (CS1). "
         "An LNA splint joins it to the spacer at the 3′ end of the ATAC bead oligo, so the "
         "guide cDNA receives the same cell barcode as the nucleus's chromatin fragments and "
         "mRNA. The guide library is sequenced with the ATAC library; the gene-expression "
         "library is sequenced separately.")
CAVEAT = ("The CAT-ATAC oligos are drawn from the published Key resources table and Methods S1. "
          "The 10x Multiome components (gel-bead oligos, Tn5 adapters, template switch oligo, "
          "cDNA, adaptor and index primers) are INFERRED from the 10x guides for kit 1000283; "
          "the study does not name a guide revision. The 10x pre-amplification primers and the "
          "reagent that joins ATAC fragments to the bead are not disclosed. The guide's "
          "constant region comes from the printed vector insert; its first five bases (GTTTC) "
          "are inferred from the insert's lower-case flank.")


OMIT_UNCHANGED = frozenset({
    "post25", "quench", "recover", "silane", "preamp_cleanup", "dilute_capture",
    "feature_input", "feature_qc", "feature_post_qc", "index_input", "index_qc",
    "index_post_qc", "crispr_pool_input"})


def render_page() -> str:
    from chemdraw import panel, workflow_from_protocol_graph, workflow_panel
    from page import head, info, table
    from protocol_views import SequencingReadout, assemble_page

    g = protocol_graph().require_publishable()
    atac_reads = sp.read_content_table(
        ATAC_LIBRARY, ATAC_PRIMERS, POOL_CYCLES,
        {"Read 1": "include", "Index 1 (i7)": "demultiplex", "Index 2 (i5)": "extract",
         "Read 2": "include"}, tuple(POOL_CYCLES))
    oligo_rows = [("1", "RT primer CS1_12bp UMI", RT_ORDERING),
                  ("2", "Splint with LNA", SPLINT_ORDERING),
                  ("5", "R2-TSO primer", R2_TSO),
                  ("8", "Partial P5 forward", PARTIAL_P5),
                  *((k, "P7-i7-R2 primer, i7 " + INDEXES[k] + " (sample sheet " + SAMPLE_SHEET_I7[k] + ")",
                     index_primer(k).lower()[:24] + INDEXES[k] + il.TRUSEQ_READ2.lower())
                    for k in INDEXES)]
    return assemble_page(g, (
        head(TITLE),
        '<main class="wrap" data-protocol-complete="true"><h1>' + TITLE + '</h1>',
        '<p>' + INTRO + ' <a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        info(CAVEAT),
        '<h2>From the perturbed cell to the pooled guide library</h2>',
        '<p>The drawings follow one guide RNA. The ATAC fragment and mRNA of the same nucleus '
        'are shown as separate molecules until the pre-amplified product is divided.</p>',
        workflow_panel(workflow_from_protocol_graph(
            g, "atac_crispr_library", omit_unchanged=OMIT_UNCHANGED)),
        '<details><summary>Full guide-library route with recovery, cleanups and QC aliquots</summary>',
        workflow_panel(workflow_from_protocol_graph(g, "atac_crispr_library")),
        '</details>',
        '<details><summary>Host chromatin (ATAC) library from the shared pre-amplified product</summary>',
        workflow_panel(workflow_from_protocol_graph(g, "atac_pool_input_taken",
                                                    stop_steps={"preamp_split"})),
        '</details>',
        '<details><summary>Host gene-expression library from the shared pre-amplified product</summary>',
        workflow_panel(workflow_from_protocol_graph(g, "gex_library", stop_steps={"preamp_split"})),
        '</details>',
        AnnotationSlot.AFTER_WORKFLOW,
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        '<h3>Guide library (in the ATAC pool)</h3>',
        '<p>Read 1 starts with the 12-base guide UMI and then reads the CS1 complement. Read 2 '
        'crosses the template-switch sequence and then reads the protospacer. Index 2 reads the '
        '8-base spacer and the 16-base cell barcode shared with the ATAC fragments of the same '
        'nucleus; Index 1 reads one of six printed i7 sequences.</p>',
        SequencingReadout("atac_crispr_library",
                          caption="Guide library with its sequencing primers").render_library(g),
        '<h3>Host ATAC library (same pool)</h3>',
        '<p>Both reads map the accessible fragment. Index 2 reads the same spacer and cell '
        'barcode as in the guide library, and Index 1 reads the ATAC sample index. Methods S1 '
        'lists five Multiome ATAC indexes (' + ", ".join(CLASHING_ATAC_INDEXES) + ') that must '
        'not be combined with the guide-library indexes.</p>',
        sp.diagram(ATAC_LIBRARY, ATAC_PRIMERS, caption="INFERRED — host ATAC library (10x Multiome layout)",
                   short_labels=True),
        atac_reads,
        '<h3>Host gene-expression library (separate run)</h3>',
        SequencingReadout("gex_library",
                          caption="INFERRED — host gene-expression library (10x Multiome layout)").render_library(g),
        AnnotationSlot.SEQUENCING,
        '</section>',
        '<details><summary>CAT-ATAC oligonucleotides as ordered</summary>',
        table(("Oligo", "Name", "Sequence"), oligo_rows),
        '</details>',
        '<p class="research-notes"><a href="' + NOTES + '">Research notes</a></p></main>',
    ))


# ---------------------------------------------------------------- self-test
def selftest():
    from checks import Check
    from storage import sources_root
    c = Check()
    g = protocol_graph()
    c("Graph passes the publication contract", g.publication_problems(), [])
    c("Splint pairs the RT primer 5′ 15 nt and the bead spacer",
      (revcomp(SPLINT_BASES[:15]), revcomp(SPLINT_BASES[15:])),
      (nx.READ1_PRIMER[:15], MX.ATAC_BEAD.get("10x spacer").top))
    c("Oligo 8 equals the Multiome SI-PCR Primer B bases", PARTIAL_P5, MX.SI_PCR_PRIMER_B)
    c("ATAC ligation precedes the 53 °C RT", list(g.steps).index("ligate25") < list(g.steps).index("rt53"),
      True)
    c("Hi-T4 ligase is added once", sum(any(x.material == "hi_t4" for x in s.inputs)
                                        for s in g.steps.values()), 1)
    c("Guide and gene-expression readouts stay separate", set(g.sequencing),
      {"gex_library", "atac_crispr_library"})
    names = [s.name for s in GUIDE_LIBRARY]
    c("Cell barcode, UMI and protospacer survive into the guide library",
      all(n in names for n in ("10x cell barcode", "Guide UMI", "Protospacer copy")), True)
    spans = sp.feature_spans(GUIDE_LIBRARY, GUIDE_PRIMERS, POOL_CYCLES)
    c("Index 2 reads the 16-base cell barcode after the 8-base spacer",
      [(x.cycles) for x in spans if x.read == "Index 2 (i5)" and x.feature is CELL], ["9–24"])
    root = sources_root() / "cat-atac__10.1016+j.crmeth.2025.101222"
    si = root / "j.crmeth.2025.101222_supp_mmc1.pdf.txt"
    main = root / "j.crmeth.2025.101222_PMC12859477.xml.txt"
    if si.exists() and main.exists():
        t = "".join(si.read_text().split()).upper()
        m = "".join(main.read_text().split()).upper()
        for name, seq in [("RT", RT_ORDERING), ("LNA splint", SPLINT_ORDERING), ("R2-TSO", R2_TSO),
                          ("partial P5", PARTIAL_P5)] + [(k, index_primer(k)) for k in INDEXES]:
            c("Methods S1 transcription " + name, seq.upper() in t, True)
        for k, seq in SAMPLE_SHEET_I7.items():
            c("Methods S1 sample-sheet i7 " + k, seq in t, True)
        c("Insert carries the drawn constant region and CS1", INSERT_EXCERPT.upper() in m, True)
        c("Methods CS1", ("CS1:" + CS1) in m, True)
    else:
        c.skip("Source transcription", "External originals unavailable")
    c.report()


if __name__ == "__main__":
    selftest()
