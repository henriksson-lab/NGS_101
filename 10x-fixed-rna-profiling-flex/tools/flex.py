"""10x Chromium Fixed RNA Profiling / Flex probe-pair chemistry."""
from __future__ import annotations
import sys
from dataclasses import replace
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import DetailView, Disposition, InputRole, MaterialKind, MolecularRelation, ProtocolGraph, SequencingPlan, StepKind, Terminal
from protocol_model import molecule, role

seg=Segment

TITLE="10x Fixed RNA Profiling (Flex)"
NOTES="01_flex.html"
SOURCE='Commercial protocol: 10x Genomics <a href="https://www.10xgenomics.com/support/cn/flex-gene-expression/documentation/steps/library-prep/chromium-fixed-rna-profiling-reagent-kits-for-singleplexed-samples-with-feature-barcode-technology-for-protein-using-barcode-oligo-capture">Fixed RNA Profiling user guide CG000674 Rev C</a>.'
SUMMARY="Gene-specific probe pairs hybridize adjacently on fixed RNA. In GEMs, their nick is sealed and the reporter receives a cell barcode and UMI. Antibody-conjugated oligos on the same fixed cells are captured by the gel-bead primer and yield a separate protein-expression library."
CAVEAT="CG000674 Rev C Appendix p. 85 prints both completed library layouts; CG000529 Rev C p. 4 prints the antibody capture oligo pattern, and CG000621 Rev D Tables 7 and 13 print physical custom RNA-probe architecture. The RNA library shell is drawn from p. 85 with the Small RNA Read 2 (Read 2S) arm; its Read 2S and i7 primer sites are derived from that printed constant, not from a printed primer. The LHS/RHS drawing follows the CG000621 custom architecture. 10x publishes commercial WTA target-region sequences through Cell Ranger; full physical LHS/RHS oligos and their barcode-mixture assignment have not been reconstructed, so the generic RNA probe region remains inferred. The protein shell is source-based, but its AB8, antibody barcode and sample index values vary by reagent or run."

def oligos():
    return [
        "<b>Flex gel-bead primer</b> — 5′-CTACACGACGCTCTTCCGATCT-[16-base cell barcode]-[12-base UMI]-TTGCTAGGACCG-3′",
        "<b>Published gene-expression reporter junction</b> — 5′-TTGCTAGGACCG-[BC8]-NN-TACGTGCTAACCGCGT-[ligated probe insert]-TGGAATTCTCGGGTGCCAAGGAACTCCAGTCAC-3′",
        "<b>Published custom Flex probe design</b> (<a href=\"https://cdn.10xgenomics.com/image/upload/v1729114202/support-documents/CG000621_CustomProbeDesign_RevD.pdf\">CG000621 Rev D Table 7</a>; not the commercial whole-transcriptome inventory) — LHS 5′-CCTTGGCACCCGAGAATTCCA-[25-nt target]-3′; RHS /5Phos/-[25-nt target]-ACGCGGTTAGCACGTA-NN-ACTTTAGG-CGGTCCTAGCAA-3′ for singleplex BC001",
        "<b>Official WTA reference example</b> — human v1.0.1 TSPAN6 spliced target-region probe_seq: GGTGACACCACAACAATGCAACGTATTTTGGATCTTGTCTACTGCATGGC (50 nt; reference sequence, not a complete physical oligo or a specimen-specific choice)",
        "<b>Protein antibody capture oligo</b> — <a href=\"https://cdn.10xgenomics.com/image/upload/v1719610805/support-documents/CG000529_DemonstratedProtocol_CellSurfaceProteinLabelingforFixedRNA_RevC.pdf\">CG000529 Rev C p. 4</a> prints /5AmMC12/CGGAGATGTGTATAAGAGACAG-N10-N15-N9-CCCATATAAGAAA for the TotalSeq-C Barcode Oligo Capture branch (N15 is the antibody feature barcode)",
    ]

# Flex probe-pair constants.  CG000621 Rev D Table 7 (custom singleplex probe design)
# prints LHS 5'-CCTTGGCACCCGAGAATTCCA-[target]-3' and RHS
# /5Phos/-[target]-ACGCGGTTAGCACGTA-NN-[BC]-CGGTCCTAGCAA-3'.  CG000674 Rev C Appendix
# p. 85 prints the same constants (as their reverse complements) in the finished
# gene-expression library, so the library below is assembled from these declarations.
LHS_CONSTANT = revcomp(il.TRUSEQ_SMALL_RNA_RA3)          # CCTTGGCACCCGAGAATTCCA
RHS_CONSTANT = "ACGCGGTTAGCACGTA"
CAPTURE_SEQUENCE = "CGGTCCTAGCAA"
GEL_BEAD_TERMINUS = "TTGCTAGGACCG"
if revcomp(CAPTURE_SEQUENCE) != GEL_BEAD_TERMINUS:
    raise ValueError("Flex gel-bead terminus must pair with the RHS capture sequence")
# CG000674 Rev C Appendix p. 85: Read 2S-side constant between the probe insert and i7.
SMALL_RNA_READ2_ARM = "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCAC"
if not SMALL_RNA_READ2_ARM.startswith(il.TRUSEQ_SMALL_RNA_RA3):
    raise ValueError("Flex Read 2S arm must begin with the LHS-constant complement")
TARGET_ARM_NT = 25   # CG000621 Rev D: 25-nt LHS and RHS target regions (50-nt probe_seq)
PROBE_BARCODE = feature("probe_barcode", "sample_index", "unknown",
                        note="Probe Barcode BC001–BC016; CG000621 Rev D says each commercial "
                             "WTA barcode ID is a mixture of four physical sequences")


def probe_pair_scene() -> Scene:
    """Flex LHS/RHS on target RNA; the Scene enforces probe/RNA pairing.

    Probe architecture follows CG000621 Rev D Table 7 (custom design); the commercial
    WTA physical oligos are not reconstructed, so target arms and BC8 stay placeholders.
    """
    sc = Scene()
    sc.strand("RNA", [seg("RHS-binding target RNA", "X" * TARGET_ARM_NT, placeholder=True,length_bp=TARGET_ARM_NT),
                      seg("LHS-binding target RNA", "X" * TARGET_ARM_NT, placeholder=True,length_bp=TARGET_ARM_NT)],
              label="fixed target RNA")
    sc.anneal("LHS", [seg("LHS constant (Read 2S side)", LHS_CONSTANT, "r2"),
                      seg("LHS target arm", "X" * TARGET_ARM_NT, placeholder=True, inferred=True,length_bp=TARGET_ARM_NT)],
              to="RNA", pair=("LHS target arm", "LHS-binding target RNA"),
              label="LHS probe", unpaired=("LHS constant (Read 2S side)",))
    sc.anneal("RHS", [seg("RHS target arm", "X" * TARGET_ARM_NT, placeholder=True, inferred=True,length_bp=TARGET_ARM_NT),
                      seg("RHS constant", RHS_CONSTANT),
                      seg("RHS NN", "NN", placeholder=True,length_bp=2),
                      seg("probe barcode", "B" * 8, "cbc", placeholder=True, inferred=True,
                          feature=PROBE_BARCODE),
                      seg("capture sequence", CAPTURE_SEQUENCE)],
              to="RNA", pair=("RHS target arm", "RHS-binding target RNA"),
              label="RHS probe", mod5="p",
              unpaired=("RHS constant", "RHS NN", "probe barcode", "capture sequence"))
    sc.arrow("LHS", "LHS 3′ end ligates to the 5′-phosphorylated RHS inside the GEM")
    sc.labels("LHS"); sc.labels("RHS")
    return sc


LIB = Construct([
    seg("P5", il.P5, "p5"),
    seg("i5", "J"*10, "cbc", placeholder=True, inferred=True,
        feature=feature("sample_index_i5", "sample_index", "unknown")),
    seg("TruSeq Read 1", il.TRUSEQ_READ1, "r1"),
    seg("cell barcode", "B"*16, "cbc", placeholder=True, inferred=True,
        feature=feature("cell_barcode", "cell_barcode", "whitelist", whitelist="10x Flex whitelist")),
    seg("UMI", "U"*12, "umi", placeholder=True, inferred=True,
        feature=feature("umi", "umi", "random")),
    seg("gel-bead capture terminus", GEL_BEAD_TERMINUS),
    seg("probe barcode (BC8)", "B"*8, "cbc", placeholder=True, inferred=True, feature=PROBE_BARCODE),
    seg("RHS NN complement", "NN", placeholder=True,length_bp=2),
    seg("RHS constant complement", revcomp(RHS_CONSTANT)),
    seg("ligated probe insert", "X"*(2*TARGET_ARM_NT), placeholder=True, inferred=True),
    seg("Small RNA Read 2 arm", SMALL_RNA_READ2_ARM, "r2"),
    seg("i7", "I"*10, "cbc", placeholder=True, inferred=True,
        feature=feature("sample_index_i7", "sample_index", "unknown")),
    seg("P7 reverse complement", il.P7_RC, "p7"),
], name="Flex gene-expression library")
_R2S_NOTE = ("Sequence derived from the Read 2S-side constant printed in CG000674 Rev C Appendix "
             "p. 85; the guide names Small RNA Read 2 but does not print the primer itself.")
PRIMERS = (sp.TRUSEQ["R1"],
           sp.custom("Index 1 (i7)", "Small RNA Index 1 (derived)", SMALL_RNA_READ2_ARM,
                     "10x CG000674 Rev C Appendix p. 85", _R2S_NOTE),
           sp.TRUSEQ["I2"],
           sp.custom("Read 2", "Small RNA Read 2 (Read 2S, derived)", revcomp(SMALL_RNA_READ2_ARM),
                     "10x CG000674 Rev C Step 6 and Appendix p. 85", _R2S_NOTE))
# CG000674 Rev C Step 6 Sequencing Parameters (p. 73): 28/10/10/90 cycles, both libraries.
READ_LENGTHS = {"Read 1": 28, "Index 1 (i7)": 10, "Index 2 (i5)": 10, "Read 2": 90}
READ_USES = {"Read 1": "extract", "Read 2": "include",
             "Index 1 (i7)": "demultiplex", "Index 2 (i5)": "demultiplex"}
_ge_issues = sp.verify(LIB, PRIMERS, required_roles=tuple(p.role for p in PRIMERS))
if _ge_issues:
    raise ValueError("Flex gene-expression library primer geometry: " + "; ".join(_ge_issues))
ANTIBODY_OLIGO = Construct([
    seg("Nextera partial Read 2", "CGGAGATGTGTATAAGAGACAG", "r2", note="5′ /5AmMC12/ antibody conjugation in CG000529 Rev C"),
    seg("antibody N10", "N"*10, placeholder=True,length_bp=10),
    seg("antibody feature barcode", "N"*15, "cbc", placeholder=True, inferred=True,
        feature=feature("antibody_feature_barcode", "feature_barcode", "unknown")),
    seg("antibody N9", "N"*9, placeholder=True,length_bp=9),
    seg("antibody capture tail", "CCCATATAAGAAA"),
], name="TotalSeq-C antibody oligo for Flex Barcode Oligo Capture")
PROTEIN_LIB = Construct([
    seg("P5", il.P5, "p5"),
    seg("i5", "J"*10, "cbc", placeholder=True, inferred=True,
        feature=feature("protein_i5", "sample_index", "unknown")),
    seg("TruSeq Read 1", il.TRUSEQ_READ1, "r1"),
    seg("GEM barcode", "B"*16, "cbc", placeholder=True, inferred=True,
        feature=feature("protein_cell_barcode", "cell_barcode", "whitelist", whitelist="10x Flex whitelist")),
    seg("UMI", "U"*12, "umi", placeholder=True, inferred=True,
        feature=feature("protein_umi", "umi", "random")),
    seg("gel-bead capture terminus", GEL_BEAD_TERMINUS),
    seg("AB8 antibody multiplex barcode", "A"*8, "cbc", placeholder=True, inferred=True,
        feature=feature("protein_ab8", "sample_index", "unknown",
                        note="Antibody Multiplexing Barcode identifies the sample; CG000674 Rev C p. 20")),
    seg("protein N5", "N"*5, placeholder=True,length_bp=5),
    seg("protein constant 1", "AACCGCGTATTCAGGT"),
    seg("protein constant 2", "TTTCTTATATGGG"),
    seg("protein N9", "N"*9, placeholder=True,length_bp=9),
    seg("antibody feature barcode", "N"*15, "cbc", placeholder=True, inferred=True,
        feature=feature("antibody_feature_barcode", "feature_barcode", "unknown")),
    seg("protein N10", "N"*10, placeholder=True,length_bp=10),
    seg("Nextera Read 2 reverse-complement arm", nx.INDEX1_PRIMER, "r2"),
    seg("i7", "I"*10, "cbc", placeholder=True, inferred=True,
        feature=feature("protein_i7", "sample_index", "unknown")),
    seg("P7 reverse complement", il.P7_RC, "p7"),
], name="Flex protein-expression library")
PROTEIN_PRIMERS = (sp.TRUSEQ["R1"], sp.NEXTERA["I1"], sp.TRUSEQ["I2"], sp.NEXTERA["R2"])
_protein_issues = sp.verify(PROTEIN_LIB, PROTEIN_PRIMERS,
                            required_roles=tuple(p.role for p in PROTEIN_PRIMERS))
if _protein_issues:
    raise ValueError("Flex protein library primer geometry: " + "; ".join(_protein_issues))
READ2_SCOPE = "CG000674 Rev C recommends 90 cycles for Read 2 and requires at least 76 bases."
FINAL_LIBRARIES=(("Final probe-derived gene-expression library", LIB, PRIMERS,
                  "INFERRED — The shell follows CG000674 Rev C Appendix p. 85; the 50-nt probe insert, probe barcode, GEM barcode, UMI and selected 10-base indexes are placeholders.",
                  "TruSeq Read 1 and the Small RNA Read 2 (Read 2S) site derived from the printed library constant. " + READ2_SCOPE),
                 ("Final antibody-derived protein-expression library", PROTEIN_LIB, PROTEIN_PRIMERS,
                  "INFERRED — The guide prints this shell and the antibody oligo pattern, but the AB8 and N15 barcode values and selected 10-base indexes are reagent- or run-dependent.",
                  "TruSeq Read 1 and Nextera Read 2 primer sites are computed on the separate protein library. " + READ2_SCOPE))

def gel_bead_primer():
    return Construct([seg("partial Read1T",il.TRUSEQ_READ1[-22:],"r1"),
        seg("cell barcode","B"*16,"cbc",placeholder=True,feature=feature("cell_barcode","cell_barcode","whitelist",whitelist="10x Flex whitelist")),
        seg("UMI","U"*12,"umi",placeholder=True,feature=feature("umi","umi","random")),
        seg("gel-bead capture terminus",GEL_BEAD_TERMINUS)],name="CG000674 RevC gel-bead primer")


def barcoded_rna_scene():
    # Single-stranded primer extension product. Complete preamplification/end
    # architectures are not recovered from the finished indexed library.
    sc=Scene();sc.strand("barcoded reporter",[*gel_bead_primer(),
        seg("probe barcode (BC8)","B"*8,"cbc",placeholder=True,inferred=True,feature=PROBE_BARCODE),
        seg("RHS NN complement","NN",placeholder=True,length_bp=2),
        seg("RHS constant complement",revcomp(RHS_CONSTANT)),
        seg("copied probe target region","X"*50,placeholder=True,inferred=True),
        seg("LHS constant complement",revcomp(LHS_CONSTANT),"r2")],
        label="single-stranded barcoded probe reporter (custom-architecture reference)")
    return sc


def antibody_barcode_copy(primer):
    copied_names = ("gel-bead capture terminus", "AB8 antibody multiplex barcode",
                    "protein N5", "protein constant 1")
    copied_region = [replace(part, inferred=True) for part in PROTEIN_LIB
                     if part.name in copied_names]
    template = Construct(complement_segments(copied_region),
                         "Inferred AB capture-side template window")
    return PrimerExtension(
        template, primer, len(GEL_BEAD_TERMINUS),
        "CG000674 Rev C describes the Gel Bead primer binding the AB capture sequence. "
        "Appendix p. 85 supports the local complementary window through AB8. "
        "The model stops before the attachment to the antibody oligo.")

# Pre-amplification and sample-index primers.  CG000674 Rev C names the stocks
# (Pre-Amp Primers C PN-2000953; Dual Index Plates TS PN-3000511 and TN PN-3000510)
# but prints no primer sequence.  The drawn primers are inferred from the printed
# Appendix p. 85 library shells: each 3' contact is a printed constant at that end of
# the barcoded reporter, and the index primers follow standard Illumina P5/P7 index
# primer architecture (TruSeq Read 1; TruSeq Small RNA RPI-style Read 2S arm; Nextera
# Read 2 arm).  Undisclosed 5' extensions of the Pre-Amp primers are not drawn.
NEXTERA_PARTIAL_READ2 = "CGGAGATGTGTATAAGAGACAG"   # CG000529 Rev C antibody oligo 5' end
PREAMP_SCOPE = ("INFERRED: 10x does not print the Pre-Amp Primers C (PN-2000953) sequences. "
                "Each drawn primer is the printed CG000674 Rev C Appendix p. 85 constant at "
                "that reporter end; any 5′ extension of the physical primers is not disclosed.")
INDEX_SCOPE = ("INFERRED: 10x does not print the Dual Index TS/TN primer sequences. The primers "
               "follow standard Illumina index-primer architecture (P5-i5-partial TruSeq Read 1; "
               "P7-i7-Read 2 arm) fitted to the printed Appendix p. 85 library shells; the selected "
               "well supplies the ten-base index values.")


def _inferred(parts):
    return [replace(part, inferred=True) for part in parts]


def preamp_primers():
    return (Construct([seg("partial Read 1T", il.TRUSEQ_READ1[-22:], "r1", inferred=True)],
                      name="Pre-Amp forward primer (inferred partial Read 1T)"),
            Construct([seg("LHS constant", LHS_CONSTANT, "r2", inferred=True)],
                      name="Pre-Amp gene-reporter primer (inferred LHS constant)"),
            Construct([seg("Nextera partial Read 2", NEXTERA_PARTIAL_READ2, "r2", inferred=True)],
                      name="Pre-Amp protein-reporter primer (inferred partial Read 2N)"))


def index_primers(kit, i7_arm, i7_arm_name):
    i5 = next(part for part in LIB if part.name == "i5")
    i7 = next(part for part in LIB if part.name == "i7")
    return (Construct([seg("P5", il.P5, "p5", inferred=True),
                       replace(i5, top="N" * 10),
                       seg("partial TruSeq Read 1", il.TRUSEQ_READ1[:24], "r1", inferred=True)],
                      name=f"Dual Index {kit} i5 primer (inferred)"),
            Construct([seg("P7", il.P7, "p7", inferred=True),
                       replace(i7, top="N" * 10),
                       seg(i7_arm_name, i7_arm, "r2", inferred=True)],
                      name=f"Dual Index {kit} i7 primer (inferred)"))


TS_PRIMERS = index_primers("TS", revcomp(SMALL_RNA_READ2_ARM), "Small RNA Read 2S arm")
TN_PRIMERS = index_primers("TN", nx.READ2_PRIMER, "Nextera Read 2 arm")


def protein_distal_copy():
    """Inferred copy beyond the AB capture window, through the antibody oligo 5′ end.

    CG000674 Rev C Appendix p. 85 prints this order in the final protein library; the
    copy ends at the complement of the CG000529 Rev C partial Nextera Read 2.
    """
    names = [part.name for part in PROTEIN_LIB]
    start = names.index("protein constant 1") + 1
    stop = next(i for i, name in enumerate(names) if name.startswith("Nextera Read 2"))
    return (*_inferred(PROTEIN_LIB.segments[start:stop]),
            seg("Nextera partial Read 2 complement", revcomp(NEXTERA_PARTIAL_READ2), "r2",
                inferred=True))


def reporter_mixture(rna_reporter, protein_reporter, *, amplified):
    scene = Scene()
    for name, material in (("probe", rna_reporter), ("protein", protein_reporter)):
        strand = next(iter(material.state.strands.values()))
        parts = strand.segs
        if amplified:
            parts = _inferred(parts)
        scene.strand(name + " population", parts,
                     label=("Preamplified " + name + " reporter (inferred primer ends)"
                            if amplified else "Recovered " + name + " reporter"))
    return scene


def cell_contents(label, *, antibody_labeled):
    """Separate RNA and surface-associated material in the same cell container."""
    sc=Scene()
    sc.strand("target RNA",[role("target RNA")],label=label+": RNA population")
    sc.strand("surface material",[role("bound antibody oligo" if antibody_labeled else "surface protein")],
              label=label+": surface-associated material")
    return sc


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    cell=g.input("cell","unfixed cell carrying target RNA and surface proteins",MaterialKind.BIOLOGICAL,
                 state=cell_contents("cell before Flex labeling",antibody_labeled=False),primary=True)
    antibody=g.input("antibody_oligo","TotalSeq-C antibody-conjugated Barcode Oligo Capture oligo",MaterialKind.SELECTION,
                     state=ANTIBODY_OLIGO, inferred=True,
                     source="10x CG000529 Rev C p. 4; N15 antibody identity depends on the conjugate")
    labeled=g.product("labeled","cell labeled with antibody-oligonucleotide conjugate",MaterialKind.MOLECULAR,
                      state=cell_contents("antibody-labeled cell",antibody_labeled=True))
    unbound_antibody=g.product("unbound_antibody","unbound antibody-oligonucleotide conjugate",MaterialKind.WASTE)
    g.react("label_antibody","Label surface protein with antibody-oligonucleotide conjugate",StepKind.BINDING,
            ((cell,InputRole.TEMPLATE),(antibody,InputRole.SELECTION)),(labeled,unbound_antibody),
            source="10x CG000529 Rev C pp. 4–5; CG000478 Rev C fixation protocol")
    g.discard(unbound_antibody,"unbound antibody conjugates are removed before fixed-cell processing")
    fixative=g.input("fixative","Flex cell fixation condition",MaterialKind.CONDITION,
                     source="10x CG000478 Rev C fixation protocol")
    fixed=g.product("fixed_labeled_cell","fixed antibody-labeled cell with target RNA",MaterialKind.MOLECULAR,
                    state=cell_contents("fixed labeled cell",antibody_labeled=True))
    g.react("fix","Fix antibody-labeled cells",StepKind.CROSS_LINKING,
            ((labeled,InputRole.TEMPLATE),(fixative,InputRole.CONDITION)),(fixed,),
            source="10x CG000478 Rev C; optional protein labeling precedes fixation")
    left=g.input("left_probe","gene-specific left probe half (custom-architecture reference)",MaterialKind.OLIGO,
        state=Construct(probe_pair_scene().strands["LHS"].segs),inferred=True,source=SOURCE+" (panel-specific physical oligo not reconstructed)")
    right=g.input("right_probe","gene-specific right probe half (custom-architecture reference)",MaterialKind.OLIGO,
        state=Construct(probe_pair_scene().strands["RHS"].segs),inferred=True,source=SOURCE+" (panel-specific physical oligo not reconstructed)")
    ab_oligo=g.input("ab_oligo","selected Antibody Multiplexing Barcode oligo AB001–AB016",MaterialKind.OLIGO,
                     inferred=True,source="10x CG000674 Rev C Probe Hybridization step 1.1h; individual physical oligo not reconstructed")
    adjacent=g.product("adjacent","adjacent probe halves hybridized on target RNA",MaterialKind.MOLECULAR,state=probe_pair_scene())
    retained_antibody=g.product("retained_antibody","antibody-conjugated capture oligo on the hybridized cell",MaterialKind.MOLECULAR,
                                state=ANTIBODY_OLIGO)
    retained_ab=g.product("retained_ab","selected Antibody Multiplexing Barcode oligo in probe-hybridized suspension",MaterialKind.MOLECULAR,
                          inferred=True,source="10x CG000674 Rev C step 1.1h; AB001–AB016 sequence choice is sample-specific")
    g.react("hybridize","Hybridize adjacent probe halves to fixed RNA",StepKind.HYBRIDIZATION,
            ((fixed,InputRole.TEMPLATE),(left,InputRole.STRUCTURAL),(right,InputRole.STRUCTURAL),(ab_oligo,InputRole.STRUCTURAL)),
            (adjacent,retained_antibody,retained_ab),
            source="10x CG000674 Rev C Step 1 Probe Hybridization overview p. 15 (overnight; Antibody Multiplexing Barcodes added simultaneously)")
    wash=g.input("post_hyb_wash","post-hybridization wash",MaterialKind.CONDITION,
                 source="10x CG000674 Rev C Step 2 overview p. 15")
    washed=g.product("washed","washed probe-hybridized cell with adjacent probe halves",MaterialKind.MOLECULAR,state=adjacent.state)
    washed_antibody=g.product("washed_antibody","antibody-conjugated capture oligo after post-hybridization wash",MaterialKind.MOLECULAR,
                              state=ANTIBODY_OLIGO)
    washed_ab=g.product("washed_ab","Antibody Multiplexing Barcode oligo retained after post-hybridization wash",MaterialKind.MOLECULAR,
                        inferred=True,source="10x CG000674 Rev C; retention mechanism of the AB oligo through washing not described in the overview")
    unbound_probes=g.product("unbound_probes","unbound LHS/RHS probes in wash supernatant",MaterialKind.WASTE)
    g.react("wash_unbound","Wash off unbound probes after hybridization",StepKind.CLEANUP,
            ((adjacent,InputRole.TEMPLATE),(retained_antibody,InputRole.STRUCTURAL),(retained_ab,InputRole.STRUCTURAL),
             (wash,InputRole.CONDITION)),(washed,washed_antibody,washed_ab,unbound_probes),changes_molecule=False,
            source="10x CG000674 Rev C p. 15: 'After hybridization, the unbound probes are washed off.'")
    g.discard(unbound_probes,"removed in the post-hybridization wash supernatant")
    filter_source = "10x CG000674 Rev C, Step 1, Post-hybridization Sample Filtration"
    filter_stock = g.input("sample_filter", "30 µm post-hybridization sample filter",
                           MaterialKind.SELECTION, source=filter_source)
    filtered = g.product("filtered_cells", "Filtered probe-hybridized cell suspension",
                         MaterialKind.MOLECULAR, state=washed.state)
    filtered_antibody = g.product("filtered_antibody", "Antibody-conjugated feature oligos on filtered cells",
                                  MaterialKind.MOLECULAR, state=washed_antibody.state)
    filtered_ab = g.product("filtered_ab", "Retained antibody multiplexing barcode view of the suspension",
                           MaterialKind.MOLECULAR, state=washed_ab.state, inferred=True)
    filter_retained = g.product("filter_retained", "Material excluded by the sample filter",
                               MaterialKind.WASTE)
    g.react("filter_sample", "Filter the washed suspension before GEM generation",
            StepKind.CLEANUP, ((washed, InputRole.TEMPLATE), (washed_antibody, InputRole.STRUCTURAL),
                               (washed_ab, InputRole.STRUCTURAL), (filter_stock, InputRole.SELECTION)),
            (filtered, filtered_antibody, filtered_ab, filter_retained),
            changes_molecule=False, source=filter_source)
    g.discard(filter_retained, "Excluded material has no assigned downstream use.")
    g.declare_reviewed_scope(("sample_filter", "filter_sample"), filter_source)
    droplets=g.input("droplets","Flex GEM partitioning condition",MaterialKind.CONDITION)
    occupied=g.product("occupied","partitioned RNA-bound adjacent probe halves",MaterialKind.MOLECULAR,state=adjacent.state)
    occupied_antibody=g.product("occupied_antibody","partitioned antibody-conjugated oligo",MaterialKind.MOLECULAR,
                                state=ANTIBODY_OLIGO)
    occupied_ab=g.product("occupied_ab","partitioned Antibody Multiplexing Barcode oligo",MaterialKind.MOLECULAR,
                          inferred=True,source="10x CG000674 Rev C GEM Generation; physical AB oligo not reconstructed")
    failed=g.product("failed","empty or unresolved GEM material",MaterialKind.MOLECULAR)
    g.react("partition","Partition hybridized RNA probes and antibody conjugates with barcoded gel beads",StepKind.PARTITION,
            ((filtered,InputRole.TEMPLATE),(filtered_antibody,InputRole.STRUCTURAL),
             (filtered_ab,InputRole.STRUCTURAL),(droplets,InputRole.CONDITION)),(occupied,occupied_antibody,occupied_ab,failed),changes_molecule=False)
    g.mark_terminal(Terminal(failed.id,Disposition.UNRESOLVED,
        "GEM products are recovered together. Barcode resolution is computational and does not establish physical removal of empty/multiplet GEM classes."))
    ligase=g.input("ligase","probe-pair ligase in GEM",MaterialKind.CATALYST,source="10x CG000674 Rev C GEM Generation p. 16; enzyme identity not named")
    reporter=g.product("reporter","ligated probe-pair reporter in GEM",MaterialKind.MOLECULAR,state=molecule("ligated Flex reporter",(role("LHS constant"),role("LHS target arm"),role("RHS target arm"),role("probe barcode"),role("capture sequence")),junctions=(("LHS target arm","RHS target arm","probe-pair ligation"),)))
    g.react("seal_probe_pair","Ligate the adjacent probe pair inside the GEM",StepKind.NICK_SEALING,((occupied,InputRole.TEMPLATE),(ligase,InputRole.CATALYST)),(reporter,),
            source="10x CG000674 Rev C p. 16: ligation seals the LHS/RHS nick while probes remain hybridized")
    bead=g.input("bead_oligo","cell-barcode/UMI gel-bead oligo CTACACGACGCTCTTCCGATCT-N16-N12-TTGCTAGGACCG",MaterialKind.OLIGO,state=gel_bead_primer(),source=SOURCE+" Appendix p. 85")
    pol=g.input("extension_polymerase","barcode-transfer polymerase",MaterialKind.CATALYST)
    barcoded=g.product("barcoded","cell-barcode/UMI-tagged probe reporters",MaterialKind.MOLECULAR,
        state=barcoded_rna_scene(),inferred=True,source="CG000674 RevC gel-bead/final constants and CG000621 RevD custom-probe architecture; selected physical target/barcode values unassigned")
    g.react("barcode","INFERRED — extend cell-barcode primer on a ligated probe reporter reference",StepKind.EXTENSION,((reporter,InputRole.TEMPLATE),(bead,InputRole.STRUCTURAL),(pol,InputRole.CATALYST)),(barcoded,),
            source="10x CG000674 Rev C p. 16: Gel Bead primer hybridizes to the capture sequence and is extended")
    protein_joined=g.product("protein_joined","antibody feature oligo attached to selected AB oligo inside GEM",MaterialKind.MOLECULAR,
                             inferred=True,source="10x CG000674 Rev C Inside Individual GEMs; bond and physical AB oligo not reconstructed")
    g.react("attach_ab","Attach Antibody Multiplexing Barcode to protein Feature Barcode inside GEM",StepKind.MAGIC,
            ((occupied_antibody,InputRole.TEMPLATE),(occupied_ab,InputRole.STRUCTURAL)),(protein_joined,),
            reason="CG000674 Rev C says the two oligos attach inside GEMs; their physical end geometry and bond formation have not yet been reconstructed from checked sources.",
            source="10x CG000674 Rev C Inside Individual GEMs, lines 1155–1165")
    local_copy = antibody_barcode_copy(bead.state)
    copy_reference = local_copy.product("Inferred copied AB capture-side window")
    g.annotate(DetailView(protein_joined.id, "INFERRED — gel-bead primer on the AB capture-side window",
                          local_copy.statement, state=local_copy.rows()))
    protein_barcoded=g.product("protein_barcoded","cell-barcode/UMI-tagged antibody feature reporter",MaterialKind.MOLECULAR,
                               state=molecule("Representative barcoded protein reporter", (
                                   *copy_reference, *protein_distal_copy())),
                               inferred=True)
    g.react("barcode_protein","Extend the gel-bead primer on the attached AB capture region inside the GEM",StepKind.EXTENSION,
            ((protein_joined,InputRole.TEMPLATE),(bead,InputRole.STRUCTURAL),(pol,InputRole.CATALYST)),
            (protein_barcoded,),source="10x CG000674 Rev C GEM Generation and CG000529 Rev C p. 4")
    reviewed=["cell","antibody_oligo","label_antibody","fixative","fix","left_probe","right_probe","hybridize",
              "ab_oligo","ligase","seal_probe_pair","droplets","partition","bead_oligo","extension_polymerase",
              "barcode","attach_ab","barcode_protein","post_hyb_wash","wash_unbound"]
    # Both reporter populations remain together through source Step3.1–3.3.
    recovery=g.input("gem_recovery","125µl Recovery Agent; invert5×,2min; remove pink oil phase (§3.1)",MaterialKind.CONDITION)
    mixed=g.product("recovered_reporters","aqueous RNA/protein reporter mixture",MaterialKind.MOLECULAR,
        state=reporter_mixture(barcoded, protein_barcoded, amplified=False))
    oil=g.product("recovery_oil","Recovery Agent/Partitioning Oil phase",MaterialKind.WASTE)
    g.react("recover_gems","Recover the aqueous reporter populations together",StepKind.EXTRACTION,
        ((barcoded,InputRole.TEMPLATE),(protein_barcoded,InputRole.TEMPLATE),(recovery,InputRole.CONDITION)),
        (mixed,oil),changes_molecule=False)
    g.discard(oil,"pink Recovery Agent/Partitioning Oil aspirated from tube bottom (§3.1e)")
    preamp_source = "CG000674 Rev C §3.2, Pre-Amplification PCR"
    preamp_pool = g.input("preamp_primer_pool", "10 µL Pre-Amp Primers C stock PN-2000953 per reaction",
                          MaterialKind.MOLECULAR, source=preamp_source)
    fwd_primer, gene_primer, protein_primer = preamp_primers()
    pre_f = g.product("preamp_forward_role", fwd_primer.name, MaterialKind.OLIGO,
                      state=fwd_primer, inferred=True, source=PREAMP_SCOPE)
    pre_r = g.product("preamp_reverse_role", gene_primer.name, MaterialKind.OLIGO,
                      state=gene_primer, inferred=True, source=PREAMP_SCOPE)
    pre_p = g.product("preamp_protein_role", protein_primer.name, MaterialKind.OLIGO,
                      state=protein_primer, inferred=True, source=PREAMP_SCOPE)
    g.react("describe_preamp_primer_pool", "Identify the primer contacts supplied by one stock",
            StepKind.GENERIC, ((preamp_pool, InputRole.TEMPLATE),), (pre_f, pre_r, pre_p),
            changes_molecule=False, source=preamp_source)
    pre_pol=g.input("preamp_polymerase","25 µL Amp Mix PN-2000047",MaterialKind.CATALYST,source=preamp_source)
    preamp_program=g.input(
        "preamp_program", "98 °C for 3 min, then 8 cycles of 98 °C for 15 s, 63 °C for 20 s "
        "and 72 °C for 1 min, then 72 °C for 1 min and hold at 4 °C. "
        "Add 35 µL pre-amplification mix to the recovered aqueous phase.",
        MaterialKind.CONDITION, source=preamp_source,
    )
    g.declare_reviewed_scope((preamp_program.id,), preamp_source)
    preamp=g.product("preamplified","eight-cycle preamplified reporter mixture",MaterialKind.MOLECULAR,
        state=reporter_mixture(barcoded, protein_barcoded, amplified=True))
    g.react("preamp_pcr","Amplify the RNA and antibody reporters together",StepKind.PCR,
        ((mixed,InputRole.TEMPLATE),(pre_f,InputRole.STRUCTURAL),(pre_r,InputRole.STRUCTURAL),
         (pre_p,InputRole.STRUCTURAL),(pre_pol,InputRole.CATALYST),(preamp_program,InputRole.CONDITION)),(preamp,),
        geometry=StrandPCRGeometry(mixed.state, (
            PCRStrandContact("probe population", pre_r.id, gene_primer, len(LHS_CONSTANT)),
            PCRStrandContact("protein population", pre_p.id, protein_primer, len(NEXTERA_PARTIAL_READ2))),
            statement=PREAMP_SCOPE + " The partial Read 1T primer acts on the copied strands, "
                      "so its site is shown on the index-PCR templates."))
    spri=g.input("preamp_cleanup","SPRIselect1.8× (126µl to70µl sample),100µl elution (§3.3)",MaterialKind.SELECTION)
    cleaned=g.product("cleaned_reporters","purified preamplified reporter mixture",MaterialKind.MOLECULAR,state=preamp.state)
    spri_waste=g.product("preamp_cleanup_waste","unbound short DNA/reagents in SPRI supernatant and ethanol washes",MaterialKind.WASTE)
    g.react("preamp_cleanup_step","SPRIselect cleanup of shared preamplification",StepKind.CLEANUP,
        ((preamp,InputRole.TEMPLATE),(spri,InputRole.SELECTION)),(cleaned,spri_waste),changes_molecule=False)
    g.discard(spri_waste,"supernatant and ethanol washes physically removed (§3.3)")
    rna_input=g.product("flex_index_template","20µl aliquot for TS gene-expression index PCR",MaterialKind.MOLECULAR,state=cleaned.state)
    protein_input=g.product("flex_protein_index_template","20µl aliquot for TN protein-expression index PCR",MaterialKind.MOLECULAR,state=cleaned.state)
    remainder=g.product("other_reporters","remaining cleaned reporter aliquots not followed",MaterialKind.MOLECULAR,state=cleaned.state)
    aliquot_rule=g.input("aliquot_rule","20µl preamp product into each §4.1/§5.1 sample-index PCR",MaterialKind.CONDITION)
    g.react("index_aliquots","Take aliquots for separate gene/protein library construction",StepKind.SAMPLING,
        ((cleaned,InputRole.TEMPLATE),(aliquot_rule,InputRole.CONDITION)),(rna_input,protein_input,remainder),changes_molecule=False)
    g.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,"The model follows20µl for each source library branch; subsequent handling of the remaining reporter mixture is unassigned."))
    def index_primer_roles(prefix, set_name, plate, section, primers):
        source = f"CG000674 Rev C §{section}, Sample Index PCR"
        stock = g.input(f"{prefix}_index_mix", f"One Dual Index {set_name} Set A well, PN-{plate}",
                        MaterialKind.MOLECULAR, source=source)
        forward = g.product(f"{prefix}_forward", primers[0].name, MaterialKind.OLIGO,
                            state=primers[0], inferred=True, source=INDEX_SCOPE)
        reverse = g.product(f"{prefix}_reverse", primers[1].name, MaterialKind.OLIGO,
                            state=primers[1], inferred=True, source=INDEX_SCOPE)
        step = f"{prefix}_index_components"
        g.react(step, "Identify the two index primers in the single transferred stock",
                StepKind.GENERIC, ((stock, InputRole.TEMPLATE),), (forward, reverse),
                changes_molecule=False, source=source)
        reviewed.extend((stock.id, step))
        return forward, reverse

    def index_geometry(template_strand, primers, i7_anneal):
        strand = cleaned.state.strands[template_strand]
        template = Construct(strand.segs, name=strand.label)
        return PCRGeometry.exact(
            template,
            PCRPrimer(primers[0].name, primers[0].top(), anneal_nt=13, inferred=True),
            PCRPrimer(primers[1].name, primers[1].top(), anneal_nt=i7_anneal, inferred=True),
            statement=INDEX_SCOPE + " The i5 primer overlaps the gel-bead partial Read 1T by "
                      "13 bases; the i7 primer anneals to the reporter's printed distal constant.")

    ge_f, ge_r = index_primer_roles("flex", "TS", "3000511", "4.1", TS_PRIMERS)
    ge_pol=g.input("flex_polymerase","Amp Mix PN-2000103/2000047",MaterialKind.CATALYST)
    kapa_source = "Roche KAPA Library Quantification KR0405 v8.17 (January 2017), pp. 1–2, Illumina kit family."
    premix = g.input("kapa_primer_premix", "Illumina Library Quantification Primer Premix",
                     MaterialKind.MOLECULAR, source=kapa_source)
    p5_sequence, p7_sequence = il.KAPA_LIBRARY_QUANTIFICATION_PRIMERS
    p5 = g.product("kapa_p5", "Primer 1 in the KAPA premix", MaterialKind.OLIGO,
                   state=Construct([Segment("KAPA Primer 1", p5_sequence)]))
    p7 = g.product("kapa_p7", "Primer 2 in the KAPA premix", MaterialKind.OLIGO,
                   state=Construct([Segment("KAPA Primer 2", p7_sequence)]))
    g.react("inventory_kapa_primers", "Identify the two primer components in the supplied premix",
            StepKind.GENERIC, ((premix, InputRole.TEMPLATE),), (p5, p7),
            changes_molecule=False, source=kapa_source)
    master_mix = g.input("kapa_master_mix", "KAPA SYBR FAST qPCR Master Mix",
                         MaterialKind.CATALYST, source=kapa_source)
    standards = g.input("kapa_calibration_standards", "Illumina library quantification DNA standards for separate reference wells",
                        MaterialKind.MOLECULAR, source=kapa_source)
    standard_curve = g.product("kapa_standard_curve", "Separate calibration curve",
                               MaterialKind.CONDITION)
    analyzed_standards = g.product("kapa_assayed_standards", "Assayed KAPA standards", MaterialKind.QC)
    g.react("kapa_calibration", "Obtain the standard curve from the independent reference wells",
            StepKind.GENERIC, ((standards, InputRole.TEMPLATE),), (standard_curve, analyzed_standards),
            changes_molecule=False, source=kapa_source)
    g.mark_terminal(Terminal(analyzed_standards.id, Disposition.QC, "Independent reference wells."))
    g.declare_reviewed_scope((premix.id, "inventory_kapa_primers", master_mix.id, standards.id,
                              "kapa_calibration"), kapa_source)
    def reserve_library_qc(prefix, library, label, section):
        source = (f"CG000674 Rev C §{section}, Post Library Construction QC, "
                  "and Appendix p. 82, Post Library Construction Quantification")
        sizing = g.product(prefix + "_fragment_qc", "1 µL of 1:80 diluted library for Bioanalyzer sizing",
                           MaterialKind.QC, state=library.state)
        assay = g.product(prefix + "_quantification_qc", "2 µL library stock for KAPA qPCR quantification",
                          MaterialKind.QC, state=library.state)
        retained = g.product(prefix + "_sequencing_stock", f"Retained {label} library",
                             MaterialKind.LIBRARY, state=library.state, inferred=library.inferred)
        step = prefix + "_allocate_library_qc"
        g.react(step, f"Allocate {label} library material for sizing and quantification",
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (sizing, assay, retained),
                source=source, changes_molecule=False)
        g.mark_terminal(Terminal(sizing.id, Disposition.QC,
            "The Bioanalyzer High Sensitivity trace gives the average size across 150–300 bp."))
        amplified_qc = g.product(f"{prefix}_kapa_qpcr_product", "Amplified analytical aliquot",
                                 MaterialKind.MOLECULAR, state=assay.state)
        g.react(f"{prefix}_library_quantification_pcr", "Amplify the separate library aliquot for quantification",
                StepKind.PCR, ((assay, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                               (p7, InputRole.STRUCTURAL), (master_mix, InputRole.CATALYST)),
                (amplified_qc,), geometry=PCRGeometry.exact(
                    assay.state, PCRPrimer("KAPA Primer 1", p5_sequence),
                    PCRPrimer("KAPA Primer 2", p7_sequence),
                    statement="Both primer components documented for the Illumina kit family match the represented P5 and P7 ends."),
                relations=(MolecularRelation.PCR_PRODUCT,),
                source=source)
        measured = g.product(f"{prefix}_kapa_measured_qc", "Analyzed KAPA qPCR aliquot", MaterialKind.QC)
        g.react(f"{prefix}_measure_library_concentration", "Estimate concentration against the separate standard curve",
                StepKind.GENERIC, ((amplified_qc, InputRole.TEMPLATE), (standard_curve, InputRole.CONDITION)),
                (measured,), changes_molecule=False, source=source)
        g.mark_terminal(Terminal(measured.id, Disposition.QC, "Independent analytical material."))
        g.declare_reviewed_scope((f"{prefix}_library_quantification_pcr", f"{prefix}_measure_library_concentration",
                                  step, retained.id), source)
        return retained

    pooling = (READ2_SCOPE + " Rev C permits pooling based on cell numbers and "
               "required per-cell depth. Samples sharing an index require separate lanes.")

    index_source = "CG000674 Rev C §§4.1 and 5.1, Sample Index PCR programs"
    index_program=g.input(
        "index_program", "98 °C for 45 s, then cycles of 98 °C for 20 s, 54 °C for 30 s "
        "and 72 °C for 20 s, then 72 °C for 1 min and hold at 4 °C",
        MaterialKind.CONDITION, source=index_source,
    )
    ge_cycles=g.input("gene_expression_cycle_basis",
                      "Gene-expression cycle table uses cell type and targeted cell recovery",
                      MaterialKind.CONDITION, source=index_source)
    pr_cycles=g.input("protein_expression_cycle_basis",
                      "Protein-expression cycle table uses targeted cell recovery",
                      MaterialKind.CONDITION, source=index_source)
    g.declare_reviewed_scope((index_program.id, ge_cycles.id, pr_cycles.id), index_source)
    ge_product=g.product("flex_pcr_product","TS-indexed gene-expression PCR product",MaterialKind.MOLECULAR,state=LIB)
    g.react("flex_pcr","Sample Index PCR with Dual Index TS SetA (§4.1)",StepKind.PCR,
        ((rna_input,InputRole.TEMPLATE),(ge_f,InputRole.STRUCTURAL),(ge_r,InputRole.STRUCTURAL),
         (ge_pol,InputRole.CATALYST),(index_program,InputRole.CONDITION),
         (ge_cycles,InputRole.CONDITION)),(ge_product,),geometry=index_geometry("probe population", TS_PRIMERS, len(LHS_CONSTANT)),
        relations=(MolecularRelation.PCR_PRODUCT,))
    ge_spri=g.input("flex_spri","SPRIselect1.0×,40µl final eluate (§4.2)",MaterialKind.SELECTION)
    ge_library=g.product("flex_library","Flex probe-derived gene-expression sequencing library",MaterialKind.LIBRARY,state=LIB,inferred=True)
    ge_waste=g.product("flex_spri_waste","gene-expression index-PCR supernatant and washes",MaterialKind.WASTE)
    g.react("flex_cleanup","SPRIselect size-selection cleanup of gene-expression library",StepKind.CLEANUP,
        ((ge_product,InputRole.TEMPLATE),(ge_spri,InputRole.SELECTION)),(ge_library,ge_waste),changes_molecule=False)
    g.discard(ge_waste,"supernatant and ethanol washes removed in §4.2")
    ge_stock = reserve_library_qc("flex_ge", ge_library, "gene-expression", "4.3")
    g.sequence(ge_stock,SequencingPlan(library=LIB,primers=PRIMERS,
        acquired_roles=("Read 1", "Index 1 (i7)", "Index 2 (i5)", "Read 2"),read_lengths=READ_LENGTHS, read_length_basis="recommended", read_uses=READ_USES, limitation=pooling))
    # Protein PCR has its own TN primer identities and distinct Nextera Read2 arm.
    pr_f, pr_r = index_primer_roles("flex_protein", "TN", "3000510", "5.1", TN_PRIMERS)
    pr_pol=g.input("flex_protein_polymerase","Amp Mix PN-2000047/2000103",MaterialKind.CATALYST)
    pr_product=g.product("flex_protein_pcr_product","TN-indexed protein-expression PCR product",MaterialKind.MOLECULAR,state=PROTEIN_LIB)
    g.react("flex_protein_pcr","Sample Index PCR with Dual Index TN SetA (§5.1)",StepKind.PCR,
        ((protein_input,InputRole.TEMPLATE),(pr_f,InputRole.STRUCTURAL),(pr_r,InputRole.STRUCTURAL),
         (pr_pol,InputRole.CATALYST),(index_program,InputRole.CONDITION),
         (pr_cycles,InputRole.CONDITION)),(pr_product,),geometry=index_geometry("protein population", TN_PRIMERS, len(NEXTERA_PARTIAL_READ2)),
        relations=(MolecularRelation.PCR_PRODUCT,))
    pr_spri=g.input("flex_protein_spri","SPRIselect1.0×,40µl final eluate (§5.2)",MaterialKind.SELECTION)
    pr_library=g.product("flex_protein_library","Flex antibody-derived protein-expression sequencing library",MaterialKind.LIBRARY,state=PROTEIN_LIB,inferred=True)
    pr_waste=g.product("flex_protein_spri_waste","protein index-PCR supernatant and washes",MaterialKind.WASTE)
    g.react("flex_protein_cleanup","SPRIselect size-selection cleanup of protein library",StepKind.CLEANUP,
        ((pr_product,InputRole.TEMPLATE),(pr_spri,InputRole.SELECTION)),(pr_library,pr_waste),changes_molecule=False)
    g.discard(pr_waste,"supernatant and ethanol washes removed in §5.2")
    pr_stock = reserve_library_qc("flex_pr", pr_library, "protein-expression", "5.3")
    g.sequence(pr_stock,SequencingPlan(library=PROTEIN_LIB,primers=PROTEIN_PRIMERS,
        acquired_roles=("Read 1", "Index 1 (i7)", "Index 2 (i5)", "Read 2"), read_lengths=READ_LENGTHS,
        read_length_basis="recommended", read_uses={**READ_USES, "Read 2": "extract"},
        limitation=pooling + " Protein-expression Read 2 carries the antibody feature barcode."))
    reviewed.extend(("gem_recovery","recover_gems","preamp_primer_pool","describe_preamp_primer_pool",
        "preamp_forward_role","preamp_reverse_role","preamp_protein_role","preamp_polymerase","preamp_pcr",
        "preamp_cleanup","preamp_cleanup_step","aliquot_rule","index_aliquots","flex_polymerase","flex_pcr","flex_spri","flex_cleanup","flex_library",
        "flex_protein_polymerase","flex_protein_pcr","flex_protein_spri","flex_protein_cleanup","flex_protein_library"))
    g.declare_reviewed_scope(reviewed,SOURCE)
    return g.require_publishable()
