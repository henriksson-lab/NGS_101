"""Phospho-seq (10x scATAC route) declaration, workflow and reaction graph.

Source authority: Blair et al., Nat. Commun. 16, 1346 (2025),
doi:10.1038/s41467-025-56590-7, open article PMC11794950 (JATS Methods "Antibody
conjugation and pooling", "Phospho-seq", "Sequencing and alignment").  The bioRxiv
preprint 10.1101/2023.03.27.534442 (which named the directory until 2026-10-17) is
superseded for active claims.  BOA/BOB sequences are not reprinted by Phospho-seq; they are taken from the
cited ASAP-seq method (Mimitou et al. 2021, PMC8763625 JATS line 234), which the
Phospho-seq Methods name as the protocol it follows for the bridge step.
"""
from chemdraw import Scene, Construct, Segment, complement_segments, feature
from multimodal_protocols import Definition
from pcr import PCRGeometry, PCRStrandContact, StrandPCRGeometry
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal)
from protocol_model import chain, molecule, role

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
CELL = role("10x scATAC droplet barcode", molecular_feature=feature("cell_barcode", "cell_barcode", "unknown"))
HASH = role("hash antibody barcode", length_bp=15,
            molecular_feature=feature("sample_hash", "sample_index", "unknown"))
ANTIBODY = role("antibody barcode", length_bp=15,
                molecular_feature=feature("antibody_barcode", "feature_barcode", "unknown"))
UMI_5 = role("tag UMI 5′ component", tag="umi", length_bp=10,
             molecular_feature=feature("tag_umi_5", "umi", "random", group="tag_umi", part="5prime"))
UMI_3 = role("tag UMI 3′ component", tag="umi", length_bp=9,
             molecular_feature=feature("tag_umi_3", "umi", "random", group="tag_umi", part="3prime"))
UMI = role("TotalSeq-B tag UMI (two components, 10 + 9 nt)", tag="umi", length_bp=19,
           molecular_feature=feature("tag_umi", "umi", "random"))
UBI = role("BOA-derived unique bridging identifier", tag="umi", length_bp=10,
           molecular_feature=feature("boa_ubi", "umi", "degenerate",
                                     note="N9V bridge sequence copied into TotalSeq-A capture products; "
                                          "ASAP-seq PMC8763625 Results and Extended Data Fig. 1b."))
I7 = role("8-nt i7 index", tag="cbc", length_bp=8,
          molecular_feature=feature("sample_index", "sample_index", "unknown"))


HASH_HANDLE = "CCTTGGCACCCGAGAATTCCA"
ANTIBODY_HANDLE = "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT"
ANTIBODY_CAPTURE = "GCTTTAAGGCCGGTCCTAGC"
TAG_TERMINUS = Segment("terminal *A*A", "AA", note="Two terminal phosphorothioate linkages as printed")
TSB_COPY_HANDLE, = complement_segments((
    Segment("TotalSeq-B tag handle", ANTIBODY_HANDLE, inferred=True),
))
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
SUMMARY = ("The mixed NextSeq run uses 34/8/16/34 cycles in R1/i7/i5/R2 order. "
           "The compatible scATAC layout places the cell barcode in Index 2. ATAC mates "
           "map accessible DNA, while separate "
           "ADT and HTO libraries report antibody and hash identities. The opening molecules "
           "already carry cell barcodes installed during GEM extension. Antibody tags carry "
           "their source-ordered UMI, and hash products acquire a BOA-derived identifier. "
           "The full preparation shows both origins. Exact native primer landings remain open.")
CAVEAT = ("INFERRED — final endpoint role order; exact bead and bridge junction geometry is not reconstructed. The published Methods print the home-conjugated TotalSeq-A-style hash and "
          "TotalSeq-B-style antibody tags, the 3′-blocked blocking oligo, the P5 primer and two "
          "indexed P7 families, and the 34/8/16/34 run. BOA and BOB are named but not reprinted; "
          "their sequences are taken from the cited ASAP-seq method. The 10x scATAC v1.1 gel-bead "
          "oligo and ATAC library steps follow the vendor kit. CG000209 Rev G documents the same-kit oligo; the study revision remains open, so the cell-barcode "
          "end and the ATAC branch are drawn at role level. INFERRED — the TotalSeq-B P7 contact uses the copied tag handle. The free TotalSeq-A spike-in, SSB "
          "pre-binding and the Phospho-seq-multi (10x Multiome) variant are described in the notes, "
          "not drawn. The author step-by-step PDFs were unreachable in this pass.")

# Branch-local endpoint roles: scaffold order remains inferred, not source-exact
# primer landing. A hash library must not inherit a TotalSeq-B UMI or antibody tag.
TAG_LIBRARY = Construct([
    role("P5 kit end", inferred=True), CELL,
    role("Read 1 / BOB capture region", inferred=True), UMI_5, ANTIBODY, UMI_3,
    role("TotalSeq-B tag handle"), I7, role("P7 end", inferred=True),
], name="Phospho-seq TotalSeq-B antibody endpoint roles")
HASH_LIBRARY = Construct([
    role("P5 kit end", inferred=True), CELL,
    role("Read 1 / BOA capture region", inferred=True), UBI, HASH,
    role("TotalSeq-A tag handle"), I7, role("P7 end", inferred=True),
], name="Phospho-seq TotalSeq-A hash endpoint roles (BOA-derived UBI)")
ATAC_LIBRARY = Construct([role("P5 end", inferred=True), CELL,
                          role("Tn5 accessible-chromatin insert"), I7,
                          role("P7 end", inferred=True)], name="Phospho-seq ATAC endpoint roles")
FINAL_LIBRARY = TAG_LIBRARY
SEQ_PRIMERS = ()
FINAL_CAPTION = ("INFERRED — tag-library role order: the bridge-capture junction and 10x "
                 "bead-oligo end are not reconstructed. TotalSeq-B carries the printed 10+9-base "
                 "intrinsic UMI; TotalSeq-A acquires a 10-base BOA-derived UBI (not an intrinsic tag UMI).")
READ_LENGTHS = {"Read 1": 34, "Index 1 (i7)": 8, "Index 2 (i5)": 16, "Read 2": 34}
ACQUIRED_ROLES = ("Read 1", "Index 1 (i7)", "Index 2 (i5)", "Read 2")
SEQUENCING_INTRO = ("Libraries pooled at 25% ADT, 10% HTO, 65% ATAC; NextSeq 550, 75-cycle High "
                    "Output kit: 34 bp Read 1, 8 bp i7, 16 bp i5, 34 bp Read 2.")
SEQUENCING_ENDING = DEFINITION.endpoint
SEQUENCING_UNAVAILABLE = ("Run lengths are published; the 10x scATAC bead oligo that supplies "
                          "the cell-barcode end is only documented for the same-kit guide comparator, so exact study primer landing remains open.")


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
    return Construct([Segment("P7 head", PHOSPHO_P7_HEAD),
                      Segment("i7", "X" * 8, "cbc", placeholder=True, length_bp=8,
                              feature=feature("sample_index", "sample_index", "unknown")),
                      Segment(name + " tail", tail)], name=name)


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
    tagmented = graph.product("tagmented_cells", "tagged cells with tagmented accessible chromatin",
                              MaterialKind.MOLECULAR, state=stained.state)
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
                         state=population_state('capturable branches',(role("tagmented accessible DNA"),),(role("bridge-bound antibody tag"),)))
    failed = graph.product("failed_partitions", "empty or ambiguous GEMs", MaterialKind.MOLECULAR)
    graph.react("partition", "Add BOA/BOB to the barcoding reaction and generate GEMs",
                StepKind.PARTITION,
                ((tagmented, InputRole.TEMPLATE), (boa, InputRole.STRUCTURAL),
                 (bob, InputRole.STRUCTURAL), (droplets, InputRole.CONDITION)),
                (gems, failed), changes_molecule=False)
    graph.mark_terminal(Terminal(failed.id, Disposition.UNRESOLVED,
        "Empty or ambiguous GEMs can yield molecules; a failed cell assignment does not establish physical removal."))
    bead = graph.input("bead_oligo", "10x scATAC gel-bead barcode oligo; exact experimental revision unassigned",
                       MaterialKind.OLIGO, source=vendor)
    gem_pol = graph.input("gem_polymerase", "10x GEM barcoding enzyme", MaterialKind.CATALYST,
                          source=vendor)
    barcoded_state = population_state(
        'barcoded Phospho-seq products',
        (CELL, role("ATAC insert")),
        (CELL, role("Hash copy; PCR contact unassigned")),
    )
    barcoded_state.strand(
        "TotalSeq-B copy",
        (CELL, *complement_segments((UMI_5, ANTIBODY, UMI_3)), TSB_COPY_HANDLE),
        label="INFERRED — TotalSeq-B tag copy reaching its printed 5′ handle",
    )
    barcoded = graph.product("barcoded_products", "cell-barcoded ATAC and antibody-tag products",
                             MaterialKind.MOLECULAR, state=barcoded_state)
    graph.react("gem_barcoding", "5 min 40 °C hybridization, then GEM incubation (bridge-mediated tag capture)",
                StepKind.EXTENSION,
                ((gems, InputRole.TEMPLATE), (bead, InputRole.STRUCTURAL),
                 (gem_pol, InputRole.CATALYST)), (barcoded,),
                reason="Bridge-oligo capture geometry with the actual study bead oligo is not "
                       "derived here.")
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
    atac_state = Scene()
    atac_state.strand("ATAC DNA", eluate.state.strands["population 1"].segs,
                      label="Cell-barcoded ATAC DNA retained on beads")
    tag_fraction_state = Scene()
    tag_fraction_state.strand("tag DNA", eluate.state.strands["population 2"].segs,
                              label="Cell-barcoded hashing product class")
    tsb_copy = eluate.state.strands["TotalSeq-B copy"]
    tag_fraction_state.strand(tsb_copy.name, tsb_copy.segs, label=tsb_copy.label)
    atac = graph.product("atac_branch", "bead-bound ATAC DNA", MaterialKind.MOLECULAR,
                         state=atac_state)
    sup = graph.product("tag_supernatant", "saved supernatant with hash and antibody tags",
                        MaterialKind.MOLECULAR, state=tag_fraction_state)
    graph.react("first_spri_split", "First SPRI: ATAC DNA on beads; supernatant saved (not discarded)",
                StepKind.CLEANUP, ((eluate, InputRole.TEMPLATE), (spri, InputRole.SELECTION)),
                (atac, sup))

    # ATAC branch: continues per the 10x kit.
    atac_fwd = graph.input("atac_forward", "10x SI-PCR primer", MaterialKind.OLIGO, source=vendor)
    atac_rev = graph.input("atac_reverse", "10x i7 sample-index primer", MaterialKind.OLIGO, source=vendor)
    atac_pol = graph.input("atac_polymerase", "10x amplification mix", MaterialKind.CATALYST, source=vendor)
    atac_lib = graph.product("atac_library", "Phospho-seq ATAC library", MaterialKind.LIBRARY,
                             state=ATAC_LIBRARY)
    graph.react("atac_pcr", "ATAC sample-index PCR as written in the 10x kit", StepKind.PCR,
                ((atac, InputRole.TEMPLATE), (atac_fwd, InputRole.STRUCTURAL),
                 (atac_rev, InputRole.STRUCTURAL), (atac_pol, InputRole.CATALYST)), (atac_lib,),
                source=vendor,
                geometry=PCRGeometry.unavailable(
                    atac.state, reason="ATAC library proceeds 'normally as written' in the "
                                         "10x scATAC v1.1 kit; exact study primer assignment remains open."))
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
    graph.sequence(atac_lib, SequencingPlan(limitation=SEQUENCING_UNAVAILABLE,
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
    tag_pool_state = Scene()
    tag_pool_state.strand("SPRI tag products", tags.state.strands["tag DNA"].segs,
                          label="42 µL contribution: SPRI-recovered tag products")
    tsb_copy = tags.state.strands["TotalSeq-B copy"]
    tag_pool_state.strand(tsb_copy.name, tsb_copy.segs, label=tsb_copy.label)
    for name, strand in aside.state.strands.items():
        tag_pool_state.strand("set-aside " + name, strand.segs,
                              label="3 µL contribution: " + strand.label)
    pooled = graph.product("tag_input", "42 µl tag eluate + 3 µl set-aside eluate",
                           MaterialKind.MOLECULAR, state=tag_pool_state)
    graph.react("combine_tag_input", "Combine with the 3 µl set-aside eluate", StepKind.POOL,
                ((tags, InputRole.TEMPLATE), (aside, InputRole.TEMPLATE)), (pooled,),
                changes_molecule=False)
    tsa_in = graph.product("tsa_input", "22.5 µl input for TotalSeq-A PCR", MaterialKind.MOLECULAR,
                           state=pooled.state)
    tsb_in = graph.product("tsb_input", "22.5 µl input for TotalSeq-B PCR", MaterialKind.MOLECULAR,
                           state=pooled.state)
    graph.react("split_tag_pcr", "Split into TotalSeq-A and TotalSeq-B PCRs", StepKind.SPLIT,
                ((pooled, InputRole.TEMPLATE),), (tsa_in, tsb_in), changes_molecule=False)
    tag_pcr_source = "Published Phospho-seq Methods, tag-library PCR, PMC11794950 line 243"
    tag_program = graph.input(
        "tag_pcr_program", "95 °C for 3 min, then 14–18 cycles of 95 °C for 20 s, "
        "60 °C for 30 s and 72 °C for 20 s, then 72 °C for 5 min",
        MaterialKind.CONDITION, source=tag_pcr_source,
    )
    graph.declare_reviewed_scope((tag_program.id,), tag_pcr_source)
    for key, label, tail, inp, endpoint in (("tsa", "TotalSeq-A (hash)", PHOSPHO_P7_TSA_TAIL, tsa_in, HASH_LIBRARY),
                                  ("tsb", "TotalSeq-B (antibody)", PHOSPHO_P7_TSB_TAIL, tsb_in, TAG_LIBRARY)):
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
        amp = graph.product(key + "_amplicon", label + " tag amplicon", MaterialKind.MOLECULAR,
                            state=endpoint)
        geometry = PCRGeometry.unavailable(
            inp.state, reason="The P5-side template end and the full initially occupied "
                              "TotalSeq-A PCR contact remain open.",
        )
        if key == "tsb":
            geometry = StrandPCRGeometry(
                inp.state,
                (PCRStrandContact("TotalSeq-B copy", p7.id, p7.state, len(tail)),),
                "INFERRED — the published TotalSeq-B P7 3′ arm can anneal on a complete "
                "copy of the printed tag handle. The P5-side contact and full PCR "
                "product geometry remain unresolved.",
            )
        graph.react(key + "_pcr", label + " PCR using its indexed P7 primer",
                    StepKind.PCR,
                    ((inp, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                     (p7, InputRole.STRUCTURAL), (enzyme, InputRole.CATALYST),
                     (other, InputRole.STRUCTURAL), (water, InputRole.CONDITION),
                     (tag_program, InputRole.CONDITION)), (amp,),
                    geometry=geometry)
        beads = graph.input(key + "_spri", "1.6× SPRI beads; elute 20 µl EB", MaterialKind.SELECTION)
        lib = graph.product(key + "_library", "Phospho-seq " + label + " library",
                            MaterialKind.LIBRARY, state=endpoint)
        waste = graph.product(key + "_waste", "unbound primers and reaction components",
                              MaterialKind.WASTE)
        graph.react(key + "_cleanup", "1.6× SPRI; elute 20 µl EB", StepKind.CLEANUP,
                    ((amp, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (lib, waste))
        graph.discard(waste, "left in the SPRI supernatant")
        lib = retain_production_library(lib, key)
        graph.sequence(lib, SequencingPlan(limitation=SEQUENCING_UNAVAILABLE,
                                           acquired_roles=ACQUIRED_ROLES,
                                           read_lengths=READ_LENGTHS))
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
