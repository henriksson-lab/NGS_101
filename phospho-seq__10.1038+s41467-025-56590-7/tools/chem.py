"""Phospho-seq (10x scATAC route) declaration, workflow and reaction graph.

Source authority: Blair et al., Nat. Commun. 16, 1346 (2025),
doi:10.1038/s41467-025-56590-7, open article PMC11794950 (JATS Methods "Antibody
conjugation and pooling", "Phospho-seq", "Sequencing and alignment").  The bioRxiv
preprint 10.1101/2023.03.27.534442 (which named the directory until 2026-10-17) is
superseded for active claims.  BOA/BOB sequences are not reprinted by Phospho-seq; they are taken from the
cited ASAP-seq method (Mimitou et al. 2021, PMC8763625 JATS line 234), which the
Phospho-seq Methods name as the protocol it follows for the bridge step.
"""
import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Scene, Construct, Segment, complement_segments, feature, revcomp
from multimodal_protocols import Definition
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal)
from protocol_model import chain, role

DEFINITION = Definition(
    "Phospho-seq — intracellular protein dynamics with chromatin accessibility",
    "10.1038/s41467-025-56590-7",
    "Blair et al., Nature Communications (2025); preprint bioRxiv 10.1101/2023.03.27.534442",
    "DNA-tagged intracellular antibodies are bridged into a 10x scATAC capture reaction; tag "
    "and ATAC branches are separated after GEM barcoding while retaining cell identity.",
    "The ATAC library and antibody/hash tag libraries share a droplet cell barcode; antibody "
    "barcodes identify total or phosphorylated targets.", "01_phospho_seq.html")

# Published PMC11794950 Methods (Antibody conjugation; Phospho-seq), 5'->3'.
PHOSPHO_HASH_A_TAIL = "A" * 28            # then *A*A: 30 A in total as printed
PHOSPHO_BLOCKER_N = "N" * 29              # then /3ddC/ ("30-nt 3' blocked" oligo)
PHOSPHO_P5 = "AATGATACGGCGACCACCGA"
PHOSPHO_P7_HEAD = "CAAGCAGAAGACGGCATACGAGAT"
PHOSPHO_P7_TSA_TAIL = "GTGACTGGAGTTCCTTGGCACCCGAGAATTCCA"
PHOSPHO_P7_TSB_TAIL = "GTGACTGGAGTTCAGACGTGTGC"
PHOSPHO_P7_TSA = PHOSPHO_P7_HEAD + "XXXXXXXX" + PHOSPHO_P7_TSA_TAIL
PHOSPHO_P7_TSB = PHOSPHO_P7_HEAD + "XXXXXXXX" + PHOSPHO_P7_TSB_TAIL
# Phospho-seq-multi additives / P5 (not drawn in the graph; listed only).
PHOSPHO_HTO_ADDITIVE = "CCTTGGCACCCGAGAATTCC"
PHOSPHO_ADT_ADDITIVE = "GTGACTGGAGTTCAGACGTGTGCTC"
PHOSPHO_MULTIOME_P5 = "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTC"
# ASAP-seq PMC8763625 JATS line 234 (inherited, see module docstring); both /3InvdT/.
PHOSPHO_BOA = "TCGTCGGCAGCGTCAGATGTGTATAAGAGACAGNNNNNNNNNVTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT"
PHOSPHO_BOB = "TCGTCGGCAGCGTCAGATGTGTATAAGAGACAGTTGCTAGGACCGGCCTTAAAGC"

# BOB is printed by the cited ASAP-seq method, not by the Phospho-seq bundle; verified
# exactly at sources/asap-seq__10.1038+s41587-021-00927-2 PMC8763625 JATS line 234 and
# MOESM1 line 256 (2026-10-17 pass).
SOURCE_OLIGO_EXCEPTIONS = {
    "bridge_bob": "Inherited from ASAP-seq (PMC8763625 JATS line 234); Phospho-seq names "
                  "BOB without reprinting it.",
}

# PMC11794950 Methods 'Antibody conjugation and pooling': 15 X hash/antibody
# bases; the TotalSeq-B molecule has two independently placed UMI components.
CELL = Segment("16-nt cell barcode", "N" * 16, "cbc", placeholder=True,
               feature=feature("cell_barcode", "cell_barcode", "unknown"))
HASH = Segment("15-nt hash barcode", "N" * 15, "cbc", placeholder=True,
               feature=feature("sample_hash", "sample_index", "unknown"))
ANTIBODY = Segment("15-nt antibody barcode", "N" * 15, "cbc", placeholder=True,
                   feature=feature("antibody_barcode", "feature_barcode", "unknown"))
UMI_5 = Segment("10-nt 5′ UMI part", "N" * 10, "umi", placeholder=True,
                feature=feature("tag_umi_5", "umi", "random", group="tag_umi", part="5prime"))
UMI_3 = Segment("9-nt 3′ UMI part", "N" * 9, "umi", placeholder=True,
                feature=feature("tag_umi_3", "umi", "random", group="tag_umi", part="3prime"))
UMI = role("TotalSeq-B tag UMI (two components, 10 + 9 nt)", tag="umi", length_bp=19,
           molecular_feature=feature("tag_umi", "umi", "random"))
UBI = role("BOA-derived unique bridging identifier", tag="umi", length_bp=10,
           molecular_feature=feature("boa_ubi", "umi", "degenerate",
                                     note="N9V bridge sequence copied into TotalSeq-A capture products; "
                                          "ASAP-seq PMC8763625 Results and Extended Data Fig. 1b."))

HASH_HANDLE = "CCTTGGCACCCGAGAATTCCA"
ANTIBODY_HANDLE = "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT"
ANTIBODY_CAPTURE = "GCTTTAAGGCCGGTCCTAGC"
TAG_TERMINUS = Segment("terminal two A", "AA", note="Two terminal phosphorothioate linkages as printed")
HASH_TAG = (Segment("hash handle", HASH_HANDLE), HASH,
            Segment("non-A anchor B", "B", placeholder=True), Segment("poly(A) tract", PHOSPHO_HASH_A_TAIL),
            TAG_TERMINUS)
ANTIBODY_TAG = (Segment("antibody-tag handle", ANTIBODY_HANDLE), UMI_5, ANTIBODY, UMI_3,
                Segment("BOB-binding tract", ANTIBODY_CAPTURE), TAG_TERMINUS)
ATAC_V11_GUIDE = (
    "https://cdn.10xgenomics.com/image/upload/v1666737555/support-documents/"
    "CG000209_Chromium_NextGEM_SingleCell_ATAC_ReagentKits_v1.1_UserGuide_RevG.pdf"
)

TITLE = DEFINITION.title
NOTES = DEFINITION.notes
SOURCE = (f'Defining source: <a href="https://doi.org/{DEFINITION.doi}">{DEFINITION.citation}</a> '
          '(PMC11794950 Methods). BOA/BOB from the cited ASAP-seq method (PMC8763625).')
CAVEAT = ("The published Methods use the 20-base P5 order and 14–18 tag-PCR cycles. "
          "The November 3, 2023 author companion gives a 22-base P5 order and 12–16 cycles. "
          "Both P5 orders prime within the same full bead-derived end. Exact study i7 words, "
          "stock lot and guide revision remain open. The display covers the selected hashed "
          "ATAC-only preparation. The Multiome variant uses separate reagents and acquisition.")

# CG000209 Rev G Appendix A1, corresponding to the named ATAC v1.1 kit.
ATAC_P5 = "AATGATACGGCGACCACCGAGATCTACAC"
ATAC_SI_P5 = "AATGATACGGCGACCACCGAGA"
ATAC_SI_P7_ARM = "GTCTCGTGGGCTCGG"
BEAD_R1_ARM = "TCGTCGGCAGCGTC"
P5_END = Segment("P5", ATAC_P5, "p5")
R1 = Segment("Read 1N", nx.READ1_PRIMER, "r1")
ATAC_R2 = Segment("Read 2N complement", revcomp(nx.READ2_PRIMER), "r2")
ATAC_INSERT = Segment("accessible chromatin fragment", "X" * 76, placeholder=True)
ATAC_BARCODED = Construct((P5_END, CELL, R1, ATAC_INSERT, ATAC_R2), name="Barcoded ATAC strand")
ATAC_BEAD = Construct((P5_END, CELL, Segment("Read 1N partial", BEAD_R1_ARM, "r1")),
                      name="ATAC v1.1 PN-2000210 gel-bead oligo")

# View the inferred captured copies from bead P5 towards the tag's oligo 5′ end.
# BOB's 22-base arm matches all of the printed capture tract and terminal AA.
# BOA's T30 matches hash A30, while its adjacent V pairs the tag's B anchor.
BOA_UBI = Segment("BOA-derived UBI", "NNNNNNNNNV", "umi", placeholder=True, feature=UBI.feature)
HASH_BARCODED = Construct(
    (P5_END, CELL, R1, BOA_UBI, Segment("BOA dT30", "T" * 30),
     *complement_segments(HASH_TAG[:2], "")),
    name="Inferred cell-barcoded hash copy",
)
TAG_BARCODED = Construct(
    (P5_END, CELL, R1, *complement_segments(ANTIBODY_TAG, "")),
    name="Inferred cell-barcoded antibody-tag copy",
)

READ_LENGTHS = {"Read 1": 34, "Index 1 (i7)": 8, "Index 2 (i5)": 16, "Read 2": 34}
ACQUIRED_ROLES = tuple(READ_LENGTHS)

ATAC_PRIMERS = tuple(sp.NEXTERA[key] for key in ("R1", "I1", "I2", "R2"))
TAG_PRIMERS = (sp.NEXTERA["R1"], sp.TRUSEQ["I1"], sp.NEXTERA["I2"], sp.TRUSEQ["R2"])
HASH_PRIMERS = (sp.NEXTERA["R1"], sp.NEXTERA["I2"])
HASH_UNPLACED = (
    sp.ReadContent("Index 1 (i7)", "8", "Library index. The native sequencing contact is open.",
                   "Demultiplex"),
    sp.ReadContent("Read 2", "34", "Hash identity in the compatible opposite-end direction. "
                   "The native Small RNA-arm sequencing contact is open.", "Identify sample hash"),
)


def population_state(label, *populations):
    """Each supplied tuple is one molecule/population, not a shared covalent chain."""
    sc=Scene()
    for index,parts in enumerate(populations):
        sc.strand(f"population {index+1}",parts,label=f"{label}: population {index+1}")
    return sc


def tag_state(*, include_antibody=False):
    """Show the published oligo bodies retained on the conjugated antibodies."""
    scene = Scene()
    scene.strand("hash", HASH_TAG, mod5="antibody-linked", label="TotalSeq-A-style hash tag")
    if include_antibody:
        scene.strand("adt", ANTIBODY_TAG, mod5="antibody-linked", label="TotalSeq-B-style antibody tag")
    scene.strand("chromatin", (role("accessible chromatin"),), label="Cellular DNA")
    return scene


def oligos():
    return (
        "<b>TotalSeq-A-style hashing tag</b> — 5′-/5AmMC12/" + HASH_HANDLE +
        "[15-nt antibody barcode]B" + PHOSPHO_HASH_A_TAIL + "*A*A-3′",
        "<b>TotalSeq-B-style antibody tag</b> — "
        "5′-/5AmMC12/" + ANTIBODY_HANDLE + "[10-nt UMI]"
        "[15-nt antibody barcode][9-nt UMI]" + ANTIBODY_CAPTURE + "*A*A-3′",
        "<b>30-nt blocking oligo</b> — 5′-" + PHOSPHO_BLOCKER_N + "/3ddC/-3′",
        "<b>Bridge oligo A (BOA, ASAP-seq)</b> — 5′-" + PHOSPHO_BOA + "/3InvdT/-3′",
        "<b>Bridge oligo B (BOB, ASAP-seq)</b> — 5′-" + PHOSPHO_BOB + "/3InvdT/-3′",
        "<b>P5 tag-library primer</b> — 5′-" + PHOSPHO_P5 + "-3′",
        "<b>TotalSeq-A P7 index-primer family</b> — 5′-" + PHOSPHO_P7_TSA + "-3′",
        "<b>TotalSeq-B P7 index-primer family</b> — 5′-" + PHOSPHO_P7_TSB + "-3′",
        "<b>Author companion P5 order, Nov 3 2023</b> — 5′-" + ATAC_SI_P5 + "-3′",
        "<b>10x v1.1 PN-2000210 bead oligo</b> — 5′-" + ATAC_P5 +
        "[16-nt cell barcode]" + BEAD_R1_ARM + "-3′",
        "<b>10x Index N Set A PN-3000427 family</b> — 5′-" + PHOSPHO_P7_HEAD +
        "[8-nt i7]" + ATAC_SI_P7_ARM + "-3′",
        "<b>Multi: HTO additive</b> — 5′-CCTTGGCACCCGAGAATT*C*C-3′",
        "<b>Multi: ADT additive</b> — 5′-GTGACTGGAGTTCAGACGTGTGC*T*C-3′",
        "<b>Multi: SI-PCR P5</b> — 5′-AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGC*T*C-3′",
    )


def workflow():
    return chain(population_state('fixed permeabilized cell',(role("accessible chromatin"),),(role("intracellular phosphoproteins"),)), (
        ("Block (with hashing antibodies and 3′-blocked N29 oligo), then stain with DNA-tagged antibodies",
         tag_state(include_antibody=True),
         "Click-conjugated (mTz/TCO) antibodies carry TotalSeq-A or TotalSeq-B style tags."),
        ("Tagment; add BOA and BOB to the barcoding mix; 5 min 40 °C before GEM incubation",
         population_state('capturable branches',(role("tagmented accessible DNA"),),(role("bridge-bound antibody tag"),)),
         "Bridge oligos make the antibody tags compatible with the gel-bead capture sequence."),
        ("Save the first-SPRI supernatant for tags; ATAC DNA stays on the beads",
         population_state('matched Phospho-seq libraries',(CELL,role("ATAC insert"),),(CELL,UMI,ANTIBODY,role("phosphoprotein tag"),)),
         "Tags are amplified from the cleaned supernatant plus 3 µl set-aside eluate."),
    ))


def _oligo(name, seq):
    return Construct([Segment(name, seq)], name=name)


def _boa():
    head, tail = PHOSPHO_BOA.split("NNNNNNNNNV")
    return Construct([Segment("BOA Read 1/ME", head),
                      Segment("N9V", "NNNNNNNNNV", placeholder=True, length_bp=10, feature=UBI.feature),
                      Segment("T30", tail)], name="BOA")


def _p7(name, tail):
    return Construct([Segment("P7 head", PHOSPHO_P7_HEAD, "p7"),
                      Segment("i7", "N" * 8, "cbc", placeholder=True,
                              feature=feature("sample_index", "sample_index", "unknown")),
                      Segment(name + " tail", tail)], name=name)


def _index_copy(graph, key, template_material, template_strand, fwd, rev, enzyme,
                reverse_contact, name, source):
    """Show P7 entry and reciprocal P5 extension as parts of the same PCR."""
    extension = PrimerExtension(template_strand, rev.state, reverse_contact,
                                "The indexed reverse primer makes the first P7-bearing copy.")
    daughter = extension.product(name + " first P7 copy")
    copy = graph.product(key + "_first_copy", daughter.name, MaterialKind.MOLECULAR,
                         state=daughter, chemical_state=daughter, inferred=True)
    graph.react(key + "_index_entry", "Make the first indexed copy within " + name,
                StepKind.EXTENSION, ((template_material, InputRole.TEMPLATE),
                                     (rev, InputRole.STRUCTURAL), (enzyme, InputRole.CATALYST)),
                (copy,), geometry=extension, source=source)
    product = Construct(complement_segments(daughter.segments, ""), name=name + " product")
    geometry = PCRGeometry.exact(
        daughter,
        PCRPrimer(rev.label, rev.state.top(), anneal_nt=reverse_contact),
        PCRPrimer(fwd.label, fwd.state.top(), anneal_nt=len(fwd.state.top())),
        statement="The short P5 primer binds the complementary bead-derived sequence. "
                  "Its extension restores the full P5 end.",
    )
    graph.declare_reviewed_scope((key + "_index_entry", copy.id), source)
    return copy, product, geometry


def protocol_graph() -> ProtocolGraph:
    d = DEFINITION
    source = f"{d.citation}; doi:{d.doi}; PMC11794950 Methods"
    vendor = (f"10x Chromium Single Cell ATAC v1.1 user guide CG000209 Rev G, kit PN-1000175 "
              f"({ATAC_V11_GUIDE}); same kit, exact study revision remains open")
    asap = "ASAP-seq, Mimitou et al. 2021, PMC8763625 JATS line 234 (cited bridge method)"
    graph = ProtocolGraph(d.title, authority=source)
    cells = graph.input("cells", "fixed, permeabilized cells", MaterialKind.BIOLOGICAL,
                        state=population_state('fixed permeabilized cell',(role("accessible chromatin"),),(role("intracellular phosphoproteins"),)),
                        primary=True)
    hashing = graph.input("hash_antibodies", "TotalSeq-A-style CD298/B2M hashing antibodies (1 µg)",
                          MaterialKind.SELECTION)
    blocker = graph.input("blocking_oligo", "100 µg 3′-blocked N29/3ddC/ single-stranded oligo",
                          MaterialKind.OLIGO,
                          state=Construct([Segment("N29", PHOSPHO_BLOCKER_N, placeholder=True,
                                                   length_bp=29), Segment("terminal dideoxyC", "C", note="/3ddC/: no 3′ OH")], name="blocking oligo"))
    hashed = graph.product("hashed_cells", "blocked, hashed cells", MaterialKind.MOLECULAR,
                           state=tag_state())
    unbound_hash = graph.product("unbound_hash", "unbound hashing antibody", MaterialKind.WASTE)
    graph.react("block_hash", "Block 30 min RT with hashing antibodies and blocking oligo; wash",
                StepKind.BINDING,
                ((cells, InputRole.TEMPLATE), (hashing, InputRole.SELECTION),
                 (blocker, InputRole.STRUCTURAL)), (hashed, unbound_hash))
    graph.discard(unbound_hash, "removed by centrifugation and wash buffer #2")
    antibodies = graph.input("antibodies", "SSB-preincubated DNA-tagged antibody pool (0.25–0.5 µg each)",
                             MaterialKind.SELECTION)
    stained = graph.product("stained_cells", "antibody-tagged hashed cells",
                            MaterialKind.MOLECULAR,
                            state=tag_state(include_antibody=True))
    unbound = graph.product("unbound_antibodies", "unbound antibody tags", MaterialKind.WASTE)
    graph.react("stain", "Pool hashed cells; stain 1 h RT; wash twice; 1x nuclei buffer; 40 µm filter",
                StepKind.BINDING,
                ((hashed, InputRole.TEMPLATE), (antibodies, InputRole.SELECTION)),
                (stained, unbound))
    graph.discard(unbound, "removed by two washes in wash buffer #2")
    transposome = graph.input("transposome", "10x ATAC enzyme (3 µl) in ATAC buffer B (7 µl)",
                              MaterialKind.ADAPTER, source=vendor)
    tn5 = graph.input("tn5", "10x ATAC Tn5 transposase", MaterialKind.CATALYST, source=vendor)
    transposed = Scene()
    shared = Segment("Accessible DNA duplex", "X" * 58, placeholder=True)
    overhang = Segment("9-nt genomic overhang", "X" * 9, placeholder=True)
    transposed.strand("ATAC Read 1N strand", (R1, overhang, shared))
    transposed.anneal("ATAC Read 2N strand", (Segment("Read 2N", nx.READ2_PRIMER, "r2"),
                                            overhang, *complement_segments((shared,))),
                      to="ATAC Read 1N strand", pair=("Accessible DNA duplex'", shared.name))
    transposed.strand("Hash tag", HASH_TAG, mod5="antibody-linked")
    transposed.strand("Antibody tag", ANTIBODY_TAG, mod5="antibody-linked")
    tagmented = graph.product("tagmented_cells", "Tagged cells with tagmented accessible chromatin",
                              MaterialKind.MOLECULAR, state=transposed)
    tn5_waste = graph.product("tn5_waste", "non-library tagmentation products", MaterialKind.MOLECULAR)
    graph.react("tagment", "Tagment 30,000 cells (10x scATAC v1.1)", StepKind.TAGMENTATION,
                ((stained, InputRole.TEMPLATE), (transposome, InputRole.STRUCTURAL),
                 (tn5, InputRole.CATALYST)), (tagmented, tn5_waste), source=vendor)
    graph.mark_terminal(Terminal(tn5_waste.id, Disposition.UNRESOLVED,
        "Candidate non-library tagmentation products are not a source-established discard fraction. "
        "Their amplification and physical recovery are not resolved by this model."))
    boa = graph.input("bridge_boa", "Bridge oligo A /3InvdT/ (0.5 µl 1 µM)", MaterialKind.OLIGO,
                      state=_boa(), source=asap)
    bob = graph.input("bridge_bob", "Bridge oligo B /3InvdT/ (0.5 µl 1 µM)", MaterialKind.OLIGO,
                      state=_oligo("BOB", PHOSPHO_BOB), source=asap)
    droplets = graph.input("droplets", "10x scATAC GEM generation with barcoding mix",
                           MaterialKind.CONDITION, source=vendor)
    gems = graph.product("gems", "GEMs with tagmented cells, bead oligos and bridge oligos",
                         MaterialKind.MOLECULAR,
                         state=tagmented.state)
    failed = graph.product("failed_partitions", "empty or ambiguous GEMs", MaterialKind.MOLECULAR)
    graph.react("partition", "Add BOA/BOB to the barcoding reaction and generate GEMs",
                StepKind.PARTITION,
                ((tagmented, InputRole.TEMPLATE), (boa, InputRole.STRUCTURAL),
                 (bob, InputRole.STRUCTURAL), (droplets, InputRole.CONDITION)),
                (gems, failed), changes_molecule=False)
    graph.mark_terminal(Terminal(failed.id, Disposition.UNRESOLVED,
        "Empty or ambiguous GEMs can yield molecules; a failed cell assignment does not establish physical removal."))
    bead = graph.input("bead_oligo", "10x scATAC v1.1 gel-bead oligo PN-2000210",
                       MaterialKind.OLIGO, state=ATAC_BEAD, source=vendor)
    gem_pol = graph.input("gem_polymerase", "10x GEM barcoding enzyme", MaterialKind.CATALYST,
                          source=vendor)
    barcoded_state = population_state(
        "Cell-barcoded strand", ATAC_BARCODED, HASH_BARCODED, TAG_BARCODED,
    )
    barcoded = graph.product("barcoded_products", "cell-barcoded ATAC and antibody-tag products",
                             MaterialKind.MOLECULAR, state=barcoded_state)
    graph.react("gem_barcoding", "GEM hybridization and extension add the bead barcode to ATAC DNA and tag copies",
                StepKind.EXTENSION,
                ((gems, InputRole.TEMPLATE), (bead, InputRole.STRUCTURAL),
                 (gem_pol, InputRole.CATALYST)), (barcoded,),
                reason="The ATAC copy follows the kit appendix. For tags, BOA anneals "
                       "to the hash A30/anchor and BOB anneals to the antibody capture tract. "
                       "The homologous Read 1N region connects each product to PN-2000210. "
                       "The exact kinetics of the serial bridge copies remain open.")
    silane = graph.input("silane_beads", "silane beads; 43.5 µl Elution Solution I",
                         MaterialKind.SELECTION, source=vendor)
    silane_eluate = graph.product("mixed_silane_eluate", "Eluate from 43.5 µL of Elution Solution I",
                                  MaterialKind.MOLECULAR, state=barcoded.state)
    silane_waste = graph.product("silane_waste", "Broken-emulsion supernatant and washes",
                                 MaterialKind.WASTE)
    graph.react("silane_cleanup", "Recover the mixed barcoded DNA from SILANE beads",
                StepKind.CLEANUP, ((barcoded, InputRole.TEMPLATE), (silane, InputRole.SELECTION)),
                (silane_eluate, silane_waste))
    graph.discard(silane_waste, "Removed from bead-bound barcoded products.")
    eluate = graph.product("silane_eluate", "40 µL eluate for SPRI cleanup", MaterialKind.MOLECULAR,
                           state=silane_eluate.state)
    aside = graph.product("set_aside", "3 µL eluate set aside for tag PCR", MaterialKind.MOLECULAR,
                          state=silane_eluate.state)
    allocation_source = "Published Phospho-seq Methods, post-SILANE eluate and tag-library PCR"
    graph.react("allocate_silane_eluate", "Allocate the recovered eluate to SPRI and the tag-PCR set-aside",
                StepKind.SPLIT, ((silane_eluate, InputRole.TEMPLATE),), (eluate, aside),
                changes_molecule=False, source=allocation_source)
    graph.declare_reviewed_scope(("allocate_silane_eluate",), allocation_source)
    spri = graph.input("first_spri", "first SPRI cleanup (step 3.2d)", MaterialKind.SELECTION,
                       source=vendor)
    tag_fraction_state = population_state("SPRI supernatant", HASH_BARCODED, TAG_BARCODED)
    atac = graph.product("atac_branch", "ATAC DNA retained on SPRI beads",
                         MaterialKind.MOLECULAR, state=ATAC_BARCODED,
                         chemical_state=ATAC_BARCODED)
    sup = graph.product("tag_supernatant", "Saved supernatant with hash and antibody tags",
                        MaterialKind.MOLECULAR, state=tag_fraction_state)
    graph.react("first_spri_split", "First SPRI: ATAC DNA stays on beads and tags stay in the saved supernatant",
                StepKind.CLEANUP, ((eluate, InputRole.TEMPLATE), (spri, InputRole.SELECTION)),
                (atac, sup))

    # ATAC branch: continues per the 10x kit.
    atac_fwd = graph.input("atac_forward", "10x SI-PCR Primer B PN-2000128",
                           MaterialKind.OLIGO, state=_oligo("Partial P5", ATAC_SI_P5),
                           source=vendor)
    atac_rev = graph.input("atac_reverse", "Index N Set A PN-3000427 family",
                           MaterialKind.OLIGO, state=_p7("ATAC i7", ATAC_SI_P7_ARM),
                           source=vendor)
    atac_pol = graph.input("atac_polymerase", "10x amplification mix",
                           MaterialKind.CATALYST, source=vendor)
    atac_copy, atac_final, atac_geometry = _index_copy(
        graph, "atac", atac, ATAC_BARCODED, atac_fwd, atac_rev, atac_pol,
        len(ATAC_SI_P7_ARM), "ATAC sample-index PCR", vendor,
    )
    atac_amplicon = graph.product("atac_amplicon", "Indexed ATAC duplex", MaterialKind.MOLECULAR,
                                  state=atac_final, chemical_state=atac_final)
    graph.react("atac_pcr", "Complete the ATAC sample-index PCR",
                StepKind.PCR,
                ((atac_copy, InputRole.TEMPLATE), (atac_fwd, InputRole.STRUCTURAL),
                 (atac_rev, InputRole.STRUCTURAL), (atac_pol, InputRole.CATALYST)),
                (atac_amplicon,), source=vendor, geometry=atac_geometry)
    selection = graph.input("atac_size_selection", "10x double-sided post-PCR SPRIselect",
                            MaterialKind.SELECTION, source=vendor)
    atac_lib = graph.product("atac_library", "Size-selected Phospho-seq ATAC library",
                             MaterialKind.LIBRARY, state=atac_final)
    off_size = graph.product("atac_off_size", "ATAC products outside the retained size window",
                             MaterialKind.WASTE)
    graph.react("atac_selection", "Retain the ATAC size range after index PCR",
                StepKind.SELECTION, ((atac_amplicon, InputRole.TEMPLATE),
                                     (selection, InputRole.SELECTION)),
                (atac_lib, off_size), changes_molecule=False, source=vendor)
    graph.discard(off_size, "Excluded by the guide's two-sided cleanup.")
    graph.declare_reviewed_scope(("atac_amplicon", "atac_size_selection", "atac_selection"), vendor)
    qc_source = "Published Phospho-seq, Sequencing and alignment, PMC11794950 JATS line 255"
    bioanalyzer = graph.input("final_bioanalyzer", "Bioanalyzer High Sensitivity DNA chip",
                              MaterialKind.CONDITION, source=qc_source)

    def retain_production_library(library, key):
        analytical = graph.product(key + "_qc_aliquot", "Analytical library aliquot",
                                   MaterialKind.QC, state=library.state)
        retained = graph.product(key + "_production", "Retained " + library.label,
                                 MaterialKind.LIBRARY, state=library.state)
        graph.react(key + "_allocate_qc", "Reserve a separate library aliquot for quantification",
                    StepKind.SPLIT, ((library,InputRole.TEMPLATE),), (retained,analytical),
                    changes_molecule=False, source=qc_source)
        result = graph.product(key + "_qc_result", "Measured library aliquot", MaterialKind.QC)
        graph.react(key + "_measure_qc", "Quantify the analytical library aliquot",
                    StepKind.GENERIC, ((analytical,InputRole.TEMPLATE),(bioanalyzer,InputRole.CONDITION)),
                    (result,), changes_molecule=False, source=qc_source)
        graph.mark_terminal(Terminal(result.id,Disposition.QC,"Separate analytical material."))
        graph.declare_reviewed_scope((key+"_allocate_qc",key+"_measure_qc",retained.id),qc_source)
        return retained

    graph.declare_reviewed_scope((bioanalyzer.id,),qc_source)
    atac_lib = retain_production_library(atac_lib, "atac")
    graph.sequence(atac_lib, SequencingPlan(library=atac_final, primers=ATAC_PRIMERS,
                                            acquired_roles=ACQUIRED_ROLES,
                                            read_lengths=READ_LENGTHS))

    # Tag branch: published Methods.
    spri32 = graph.input("tag_spri_beads", "32 µl SPRI beads; 80% EtOH; elute 42 µl EB",
                         MaterialKind.SELECTION)
    tags = graph.product("tag_clean", "cleaned tag fraction", MaterialKind.MOLECULAR,
                         state=sup.state)
    tag_waste = graph.product("tag_spri_waste", "unbound supernatant", MaterialKind.WASTE)
    graph.react("tag_spri", "Bind supernatant to 32 µl SPRI 5 min; wash; elute 42 µl EB",
                StepKind.CLEANUP, ((sup, InputRole.TEMPLATE), (spri32, InputRole.SELECTION)),
                (tags, tag_waste))
    graph.discard(tag_waste, "removed from the SPRI-bound tag fraction")
    tag_pool_state = population_state("Tag PCR input", HASH_BARCODED, TAG_BARCODED)
    tag_pool_state.strand("Set-aside ATAC population", ATAC_BARCODED,
                          label="Barcoded ATAC can accompany the set-aside")
    pooled = graph.product("tag_input", "42 µl tag eluate + 3 µl set-aside eluate",
                           MaterialKind.MOLECULAR, state=tag_pool_state)
    graph.react("combine_tag_input", "Combine with the 3 µl set-aside eluate", StepKind.POOL,
                ((tags, InputRole.TEMPLATE), (aside, InputRole.TEMPLATE)), (pooled,),
                changes_molecule=False)
    tsa_in = graph.product("tsa_input", "22.5 µl input for TotalSeq-A PCR", MaterialKind.MOLECULAR,
                           state=HASH_BARCODED, chemical_state=HASH_BARCODED)
    tsb_in = graph.product("tsb_input", "22.5 µl input for TotalSeq-B PCR", MaterialKind.MOLECULAR,
                           state=TAG_BARCODED, chemical_state=TAG_BARCODED)
    graph.react("split_tag_pcr", "Split the mixed pool. Each input view follows the tag amplified in its PCR", StepKind.SPLIT,
                ((pooled, InputRole.TEMPLATE),), (tsa_in, tsb_in), changes_molecule=False)
    tag_pcr_source = "Published Phospho-seq Methods, tag-library PCR, PMC11794950 line 243"
    tag_program = graph.input(
        "tag_pcr_program", "95 °C for 3 min, then 14–18 cycles of 95 °C for 20 s, "
        "60 °C for 30 s and 72 °C for 20 s, then 72 °C for 5 min",
        MaterialKind.CONDITION, source=tag_pcr_source,
    )
    graph.declare_reviewed_scope((tag_program.id,), tag_pcr_source)
    for key, label, tail, inp, template, contact, primers in (
        ("tsa", "TotalSeq-A (hash)", PHOSPHO_P7_TSA_TAIL, tsa_in,
         HASH_BARCODED, len(HASH_HANDLE), HASH_PRIMERS),
        ("tsb", "TotalSeq-B (antibody)", PHOSPHO_P7_TSB_TAIL, tsb_in,
         TAG_BARCODED, len(PHOSPHO_P7_TSB_TAIL), TAG_PRIMERS),
    ):
        p5 = graph.input(key + "_p5", "P5 primer (2.5 µl 10 µM)", MaterialKind.OLIGO,
                         state=_oligo("P5 primer", PHOSPHO_P5))
        p7 = graph.input(key + "_p7", label + " indexed P7 primer", MaterialKind.OLIGO,
                         state=_p7(label + " P7", tail))
        mix_source = tag_pcr_source
        kapa = graph.input(key + "_kapa", "2× KAPA HotStart ReadyMix (50 µl)",
                           MaterialKind.MOLECULAR, source=mix_source)
        enzyme = graph.product(key + "_polymerase", "Polymerase from the ReadyMix",
                               MaterialKind.CATALYST)
        other = graph.product(key + "_mix_components", "Other constituents of the same ReadyMix",
                              MaterialKind.MOLECULAR)
        graph.react(key + "_mix_inventory", "Identify co-present ReadyMix contributions",
                    StepKind.GENERIC, ((kapa, InputRole.TEMPLATE),), (enzyme, other),
                    changes_molecule=False, source=mix_source)
        water = graph.input(key + "_water", "22.5 µl separately added water",
                            MaterialKind.CONDITION, source=mix_source)
        graph.declare_reviewed_scope((key + "_mix_inventory", water.id), mix_source)
        first, endpoint, geometry = _index_copy(
            graph, key, inp, template, p5, p7, enzyme, contact,
            label + " tag PCR", tag_pcr_source,
        )
        amp = graph.product(key + "_amplicon", label + " tag amplicon",
                            MaterialKind.MOLECULAR, state=endpoint, chemical_state=endpoint)
        graph.react(key + "_pcr", "Complete the " + label + " tag PCR",
                    StepKind.PCR,
                    ((first, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                     (p7, InputRole.STRUCTURAL), (enzyme, InputRole.CATALYST),
                     (other, InputRole.STRUCTURAL), (water, InputRole.CONDITION),
                     (tag_program, InputRole.CONDITION)), (amp,), geometry=geometry)
        beads = graph.input(key + "_spri", "1.6× SPRI beads; elute 20 µl EB", MaterialKind.SELECTION)
        lib = graph.product(key + "_library", "Phospho-seq " + label + " library",
                            MaterialKind.LIBRARY, state=endpoint)
        waste = graph.product(key + "_waste", "unbound primers and reaction components",
                              MaterialKind.WASTE)
        graph.react(key + "_cleanup", "1.6× SPRI; elute 20 µl EB", StepKind.CLEANUP,
                    ((amp, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (lib, waste))
        graph.discard(waste, "left in the SPRI supernatant")
        lib = retain_production_library(lib, key)
        graph.sequence(lib, SequencingPlan(
            library=endpoint, primers=primers,
            acquired_roles=tuple(primer.role for primer in primers),
            read_lengths={primer.role: READ_LENGTHS[primer.role] for primer in primers},
            unplaced_reads=HASH_UNPLACED if key == "tsa" else (),
            limitation=("Compatible standard Nextera Read 1N and i5 contacts are shown. "
                        "The article gives mixed-run cycles and the indexed Small RNA PCR order. "
                        "The native hash Read 2 and i7 sequencing oligos remain unassigned."
                        if key == "tsa" else
                        "Compatible Nextera Read 1N and i5, and TruSeq DNA Read 2 and i7 "
                        "contacts are inferred from the inherited and printed arms."),
        ))
    graph.declare_reviewed_scope((
        "cells", "hash_antibodies", "blocking_oligo", "block_hash", "hashed_cells", "unbound_hash",
        "antibodies", "stain", "stained_cells", "unbound_antibodies",
        "bridge_boa", "bridge_bob", "transposome", "tn5", "tagment", "droplets",
        "bead_oligo", "gem_polymerase", "silane_beads", "first_spri",
        "atac_forward", "atac_reverse", "atac_polymerase", "atac_pcr", "atac_library", "partition", "gem_barcoding", "silane_cleanup", "silane_eluate",
        "set_aside", "first_spri_split", "atac_branch", "tag_supernatant", "tag_spri_beads",
        "tag_spri", "tag_clean", "combine_tag_input", "tag_input", "split_tag_pcr", "tsa_input", "tsb_input",
        "tsa_p5", "tsa_p7", "tsa_kapa", "tsa_pcr", "tsa_amplicon", "tsa_spri", "tsa_cleanup", "tsa_library",
        "tsb_p5", "tsb_p7", "tsb_kapa", "tsb_pcr", "tsb_amplicon", "tsb_spri", "tsb_cleanup", "tsb_library",
    ), source)
    return graph.require_publishable()
