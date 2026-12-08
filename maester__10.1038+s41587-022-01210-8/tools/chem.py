"""MAESTER 10x Genomics 3' v3 branch: source-owned declarations and reaction graph.

Sources: typeset 2022 article, Methods "10x Genomics" library,
"Mitochondrial alteration enrichment for MAESTER from 10x Genomics" and
"MAESTER read processing." Supplementary Table 3 (MOESM5 workbook, sheet
"MAESTER 10x", text lines 4-8, 11-77 primer mixes, 78-125 sample-index primers
and footnotes).  Supplementary Figure 3 (MOESM1 PDF p. 3, rendered) draws the
final 10x product.
"""
from __future__ import annotations
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from chemdraw import Construct, Segment, feature, revcomp
import illumina as il
import seqprimers as sp
from pcr import PCRGeometry, PCRPrimer
from protocol_handoff import declare_input_origin
from protocol_graph import (AnnotationSlot, Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceDiscrepancy, StepKind, Terminal)

TITLE = "MAESTER — mitochondrial variant enrichment from scRNA-seq"
NOTES = "01_maester.html"
SOURCE = ('Defining source: <a href="https://doi.org/10.1038/s41587-022-01210-8">'
          'Miller et al., <i>Nature Biotechnology</i> (2022)</a>.')

# Supplementary Table 3 (MOESM5, sheet "MAESTER 10x"), verbatim 5'->3'.
PARTIAL_READ1 = "CTACACGACGCTCTTCCGATCT"      # line 4, optional cDNA amplification primer
P5_GENERIC = "AATGATACGGCGACCACCGAGATCTACAC"  # line 6
CI7P = "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCAC"    # line 7, Index 1 spike-in (reverse-complement workflow)
CI5P = "AGATCGGAAGAGCGTCGTGTAGGGAAAGA"        # line 8, Index 2 spike-in (reverse-complement workflow)
HANDLE = "CACCCGAGAATTCCA"                   # common 5' part of every mitochondrial primer
ND1_4009 = HANDLE + "AACACCCTCACCACTACAATCT"  # line 11, PvG1218_MT-ND1_4009 (representative)
CO1_6547_TARGET = "TCAACACCACCTTCTTCGACC"    # line 46, PvG1227_MT-CO1_6547 (mix 4, Fig. 3)
GOT_P5_TAIL = "TCTTTCCCTACACGACGCTC"          # GoT-P5-i5-BCXX after P5 + 8-nt i5 (lines 101-124)
GOT_P7_ARM = "GTGACTGGAGTTCCTTGG" + HANDLE    # GoT-P7-i7-BCXX after P7 + 8-nt i7 (lines 78-100)
GOT_P5 = P5_GENERIC + "N" * 8 + GOT_P5_TAIL
GOT_P7 = il.P7 + "N" * 8 + GOT_P7_ARM
if not GOT_P5.startswith(il.P5) or not GOT_P7_ARM.endswith(HANDLE):
    raise AssertionError("Supplementary Table 3 primer transcription changed")

# GoT-P5-i5 anneals to the 10x cDNA Read 1 end through its 3' 13 nt.
_OVERLAP = 13
if GOT_P5_TAIL[-_OVERLAP:] != PARTIAL_READ1[:_OVERLAP]:
    raise AssertionError("GoT-P5-i5 tail does not overlap PartialRead1")
READ1_ARM = GOT_P5_TAIL + PARTIAL_READ1[_OVERLAP:]

CELL = feature("maester_10x_cell_barcode", "cell_barcode", "whitelist",
               whitelist="10x Genomics 3′ v3 gel-bead barcode")
UMI = feature("maester_10x_umi", "umi", "random")
I5 = feature("maester_i5", "sample_index", "fixed",
             note="GoT-P5-i5-BC01–BC24, Supplementary Table 3; added in PCR1")
I7 = feature("maester_i7", "sample_index", "fixed",
             note="GoT-P7-i7-BC01–BC24, Supplementary Table 3; added in PCR2")


def _cell_core():
    # Supplementary Figure 3 draws a 16-position CB and 12-position UMI before poly(dT).
    return [Segment("cell barcode", "J" * 16, "cbc", placeholder=True, feature=CELL),
            Segment("UMI", "N" * 12, "umi", placeholder=True, feature=UMI),
            Segment("poly(dT)", "T" * 10, placeholder=True)]


MT_SITES = "mitochondrial target-primer sites"

def co1_primer_copy():
    return Segment("MT-CO1_6547 primer copy", revcomp(CO1_6547_TARGET))


def cdna_template():
    return Construct([Segment("10x partial Read 1", PARTIAL_READ1, "r1"), *_cell_core(),
                      Segment("transcript 3′ portion (antisense)", "X" * 20, placeholder=True),
                      Segment(MT_SITES, "X" * 22, placeholder=True),
                      Segment("upstream transcript and TSO end", "X" * 12, placeholder=True)],
                     name="10x 3′ v3 full-length cDNA")


def pcr1_product(*, show_co1=False):
    target = (co1_primer_copy() if show_co1 else
              Segment("target-primer site (reverse complement)", "X" * 22, placeholder=True))
    return Construct([Segment("P5", P5_GENERIC, "p5"),
                      Segment("i5", "N" * 8, "cbc", placeholder=True, feature=I5),
                      Segment("Read 1 arm", READ1_ARM, "r1"), *_cell_core(),
                      Segment("transcript 3′ portion (antisense)", "X" * 20, placeholder=True),
                      target,
                      Segment("handle reverse complement", revcomp(HANDLE), "r2")],
                     name="PCR1 mitochondrial amplicon")


FINAL_LIBRARY = Construct([
    Segment("P5", P5_GENERIC, "p5"),
    Segment("i5", "N" * 8, "cbc", placeholder=True, feature=I5),
    Segment("Read 1 arm", READ1_ARM, "r1"), *_cell_core(),
    Segment("mitochondrial transcript (antisense)", "X" * 20, placeholder=True),
    co1_primer_copy(),
    Segment("GoT-P7 arm reverse complement", revcomp(GOT_P7_ARM), "r2"),
    Segment("i7 reverse complement", "N" * 8, "cbc", placeholder=True, feature=I7),
    Segment("P7 reverse complement", il.P7_RC, "p7")], name="MAESTER 10x library")

_T3 = "Miller et al. 2022, Supplementary Table 3"
SEQ_PRIMERS = (
    sp.TRUSEQ["R1"],
    sp.custom("Index 1 (i7)", "10x-Ci7P", CI7P, _T3,
              "Printed for the NovaSeq reverse-complement workflow; forward-strand runs use standard primers."),
    sp.custom("Index 2 (i5)", "10x-Ci5P", CI5P, _T3,
              "Printed for the NovaSeq reverse-complement workflow; forward-strand runs use standard primers."),
)
READ_LENGTHS = {"Read 1": 28, "Index 1 (i7)": 8, "Index 2 (i5)": 8}
READ_2 = sp.read_spec(
    "Read 2", 256,
    "Mitochondrial primer target sequence, then the mitochondrial transcript toward its poly(A) end. "
    "The first 24 bases are trimmed before alignment.",
    "include",
)


def oligos():
    rows = (("PartialRead1 (optional cDNA amplification)", PARTIAL_READ1),
            ("PvG1227_MT-CO1_6547 (Figure 3 example from mix 4)", HANDLE + CO1_6547_TARGET),
            ("PvG1218_MT-ND1_4009 (mix 1)", ND1_4009),
            ("GoT-P5-i5-BCXX (PCR1; N = 8-nt i5)", GOT_P5),
            ("P5-generic (PCR2)", P5_GENERIC),
            ("GoT-P7-i7-BCXX (PCR2; N = 8-nt i7)", GOT_P7),
            ("10x-Ci7P (Index 1, reverse-complement workflow)", CI7P),
            ("10x-Ci5P (Index 2, reverse-complement workflow)", CI5P))
    return [f"<b>{name}</b> (Supplementary Table 3, 5′→3′): <code>{seq}</code>" for name, seq in rows]


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    template = cdna_template()
    cdna = graph.input("cdna", "Pooled amplified 10x 3′ v3 cDNA taken before fragmentation and sample indexing",
                       MaterialKind.MOLECULAR, state=template, primary=True)
    dilution = graph.input("pcr1_dilution", "Source dilution to 20 ng in 16 µl per reaction",
                           MaterialKind.CONDITION)
    mix_source = SOURCE + " (10x PCR1 Methods; Supplementary Table 3)"
    mixes = (("1", 11), ("2", 11), ("3", 10), ("4", 8), ("5", 5), ("6", 5),
             ("7", 4), ("8", 2), ("R1", 3), ("R2", 2), ("R3", 2), ("R4", 2))
    templates = tuple(graph.product(
        f"pcr1_template_{mix.lower()}", f"Separate sample cDNA aliquot for mix {mix}",
        MaterialKind.MOLECULAR, state=cdna.state) for mix, _ in mixes)
    graph.react("prepare_pcr1_template", "Dilute and allocate the sample cDNA to 12 PCR1 tubes",
                StepKind.SPLIT, ((cdna, InputRole.TEMPLATE), (dilution, InputRole.CONDITION)),
                templates, changes_molecule=False, source=mix_source)
    p5 = graph.input("got_p5", "GoT-P5-i5-BCXX indexed P5 primer",
                     MaterialKind.OLIGO,
                     state=Construct([Segment("GoT-P5-i5", GOT_P5)]), source=mix_source)
    kapa1 = graph.input("pcr1_polymerase", "KAPA HiFi HotStart ReadyMix; 6 cycles 98/65/72 °C",
                        MaterialKind.CATALYST)
    shares = []
    for (mix, count), aliquot in zip(mixes, templates, strict=True):
        mt = graph.input(f"mt_primers_{mix.lower()}", f"Mix {mix}, {count} handle-tailed mitochondrial primers",
                         MaterialKind.OLIGO, source=mix_source)
        pcr1 = graph.product(f"pcr1_{mix.lower()}", f"PCR1 products of mix {mix}",
                             MaterialKind.MOLECULAR, state=pcr1_product(show_co1=mix == "4"),
                             inferred=True)
        pcr_id = f"pcr1_multiplex_{mix.lower()}"
        graph.react(pcr_id, f"PCR1 with mitochondrial primer mix {mix}", StepKind.PCR,
                    ((aliquot, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                     (mt, InputRole.STRUCTURAL), (kapa1, InputRole.CATALYST)),
                    (pcr1,), source=mix_source,
                    geometry=PCRGeometry.regional(
                        aliquot.state, PCRPrimer("GoT-P5-i5-BCXX", GOT_P5, anneal_nt=_OVERLAP),
                        reverse_pool=f"Mix {mix} ({count} mitochondrial primers)",
                        reverse_region=MT_SITES,
                        statement="The common primer contacts the 10x Read 1 end. "
                                  "Each reverse primer has a distinct transcript site."))
        share = graph.product(f"pcr1_share_{mix.lower()}", f"Contribution from mix {mix} to the sample pool",
                              MaterialKind.MOLECULAR, state=pcr1.state)
        remainder = graph.product(f"pcr1_remainder_{mix.lower()}", f"Untransferred mixture from mix {mix}, if any",
                                  MaterialKind.MOLECULAR, state=pcr1.state)
        transfer_id = f"pcr1_transfer_{mix.lower()}"
        graph.react(transfer_id, f"Withdraw the pooling contribution from mix {mix}", StepKind.SPLIT,
                    ((pcr1, InputRole.TEMPLATE),), (share, remainder),
                    changes_molecule=False, source=mix_source)
        graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                     "The preparation does not assign a downstream use."))
        graph.declare_reviewed_scope((mt.id, pcr_id, transfer_id), mix_source)
        shares.append(share)

    co1_share = graph.materials["pcr1_share_4"]
    mixture = graph.product("pcr1_mixture", "Combined PCR1 products", MaterialKind.MOLECULAR,
                            state=co1_share.state)
    graph.react("pool_pcr1", "Pool contributions from the 12 PCR1 reactions",
                StepKind.POOL, tuple((share, InputRole.TEMPLATE) for share in shares),
                (mixture,), changes_molecule=False, source=mix_source,
                reason="The duplex follows the Figure 3 MT-CO1 example from mix 4 through the pool. "
                       "The other mixtures contribute amplicons covering additional target intervals.")
    ampure1 = graph.input("ampure_1x", "1× AMPure XP; elute 20 µl H2O",
                          MaterialKind.SELECTION)
    pooled = graph.product("pooled_pcr1", "pooled, purified PCR1 amplicons", MaterialKind.MOLECULAR,
                           state=mixture.state)
    waste1 = graph.product("pcr1_primers", "free primers and short products", MaterialKind.WASTE)
    graph.react("pool_cleanup", "Purify the combined PCR1 reactions", StepKind.CLEANUP,
                ((mixture, InputRole.TEMPLATE), (ampure1, InputRole.SELECTION)), (pooled, waste1))
    graph.discard(waste1, "is removed by 1× AMPure XP")
    pcr2_input = graph.product("pcr2_input", "18 µl purified PCR1 eluate for indexing",
                               MaterialKind.MOLECULAR, state=pooled.state)
    remaining = graph.product("pcr1_remaining", "Remaining 2 µl PCR1 eluate",
                              MaterialKind.MOLECULAR, state=pooled.state)
    graph.react("allocate_pcr2", "Withdraw the 18 µl indexing PCR aliquot", StepKind.SPLIT,
                ((pooled, InputRole.TEMPLATE),), (pcr2_input, remaining))
    graph.mark_terminal(Terminal(remaining.id, Disposition.UNRESOLVED,
                                 "The article gives the eluate and transfer volumes, but no later use."))
    p5g = graph.input("p5_generic", "P5-generic primer", MaterialKind.OLIGO,
                      state=Construct([Segment("P5-generic", P5_GENERIC, "p5")]))
    p7 = graph.input("got_p7", "GoT-P7-i7-BCXX indexed P7 primer", MaterialKind.OLIGO,
                     state=Construct([Segment("GoT-P7-i7", GOT_P7)]))
    kapa2 = graph.input("pcr2_polymerase", "KAPA HiFi HotStart ReadyMix; 6 cycles 98/60/72 °C",
                        MaterialKind.CATALYST)
    library = graph.product("pcr2", "indexed MAESTER library", MaterialKind.LIBRARY, state=FINAL_LIBRARY)
    graph.react("pcr2_index", "PCR2: add the indexed P7 end", StepKind.PCR,
                ((pcr2_input, InputRole.TEMPLATE), (p5g, InputRole.STRUCTURAL), (p7, InputRole.STRUCTURAL),
                 (kapa2, InputRole.CATALYST)), (library,),
                geometry=PCRGeometry.exact(
                    pcr2_input.state, PCRPrimer("P5-generic", P5_GENERIC),
                    PCRPrimer("GoT-P7-i7-BCXX", GOT_P7, anneal_nt=len(HANDLE)),
                    statement="Supplementary Table 3 and Methods: P5-generic plus GoT-P7-i7 (5 µM mix), KAPA, 6 cycles."))
    ampure2 = graph.input("ampure_08x", "0.8× AMPure XP; elute 20 µl TE", MaterialKind.SELECTION)
    clean = graph.product("library", "purified MAESTER library (300–1,500 bp)", MaterialKind.LIBRARY,
                          state=FINAL_LIBRARY)
    waste2 = graph.product("pcr2_waste", "primers and short products", MaterialKind.WASTE)
    graph.react("final_cleanup", "Purify the library", StepKind.CLEANUP,
                ((library, InputRole.TEMPLATE), (ampure2, InputRole.SELECTION)), (clean, waste2))
    graph.discard(waste2, "is removed by 0.8× AMPure XP")
    graph.sequence(clean, SequencingPlan(
        library=FINAL_LIBRARY, primers=SEQ_PRIMERS,
        read_lengths=READ_LENGTHS, unplaced_reads=(READ_2,),
        read_uses={"Read 1": "extract", "Index 1 (i7)": "demultiplex", "Index 2 (i5)": "demultiplex"},
        limitation="The Methods specify the Read 2 direction and cycles. "
                   "The exact occupied Read 2 sequencing primer remains open.",
    ))
    graph.annotate(SourceDiscrepancy(
        "library", "Published primer names differ",
        (SourceClaim("Final Methods, MAESTER from 10x Genomics, PCR1/PCR2",
                     "PCR1 uses GoT-P5-i5-BCXX; PCR2 uses P5-generic and XV-P7-i7-BCXX"),
         SourceClaim("Supplementary Figure 3 (MOESM1 p. 3)",
                     "PCR1 drawn with XV-P5-i5-BCXX; PCR2 with XV-P7-i7-BCXX"),
         SourceClaim("Supplementary Table 3 (MOESM5 lines 78–125)",
                     "only GoT-P7-i7-BC01–24 and GoT-P5-i5-BC01–24 are printed; PCR2 footnote uses GoT-P7-i7-BCXX")),
        "The model uses the Supplementary Table 3 names and sequences.",
        "The final product drawn in Supplementary Figure 3 matches the Table 3 GoT-P5-i5 and GoT-P7-i7 sequences.",
        "The model treats XV as an alias. A distinct XV oligo assignment remains open.",
        slot=AnnotationSlot.BEFORE_WORKFLOW))
    graph.declare_reviewed_scope((
        "cdna", "pcr1_dilution", "prepare_pcr1_template", "got_p5", "pcr1_polymerase", "pool_pcr1", "ampure_1x", "pool_cleanup",
        "allocate_pcr2",
        "p5_generic", "got_p7", "pcr2_polymerase", "pcr2_index", "ampure_08x", "final_cleanup", "library"),
        SOURCE)
    declare_input_origin(
        graph, "cdna", protocol="10x-chromium-single-cell-3-ge-v3",
        stage="Full-length amplified cDNA pooled by sample before fragmentation and sample indexing",
        page="10x-3prime-v3.html",
        source="Miller et al., final 2022 10x Genomics and MAESTER from 10x Genomics Methods; "
               "Supplementary Table 3 and Figure 3.",
        limitation="CG000183 Rev A §2.3 supplies a stage-matched purified stock. The study guide "
                   "revision, sampled fraction, mitochondrial target occupancy and first-cycle "
                   "products remain open. The handoff is a source-named link.",
    )
    return graph.require_publishable()
