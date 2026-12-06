"""ASAP-seq molecular model.

Authority: Mimitou et al., Nat. Biotechnol. 39:1246 (2021), PMC8763625 Methods
"Cell fixation and permeabilization for ASAP-seq" and "Transposition and barcoding
for ASAP-seq"; publisher supplementary protocol MOESM1 (ASAP-seq protocol, Sept 2020).
The 10x scATAC v1.1 constant arms come from the cited CG000209 Rev D Appendix pp. 49–50.
The drawn antibody-tag library is the
TotalSeq-A/BOA branch; TotalSeq-B/BOB and hashtag (D7xx) libraries are not drawn.
"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, feature, revcomp
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (Highlight, Disposition, InputRole, MaterialKind, ProtocolGraph, Terminal,
                            SequencingPlan, StepKind)
from protocol_model import molecule, role

ARTICLE = '<a href="https://doi.org/10.1038/s41587-021-00927-2">Mimitou et al., <i>Nature Biotechnology</i> (2021)</a>'
SOURCE = "Defining source: " + ARTICLE + "."
GUIDE = ('<a href="https://assets.ctfassets.net/an68im79xiti/7L2MU4QSWfrEgd2h13Efac/d5326fcdc6363aa04e4fdf11b2a1f2f8/'
         'CG000209_Chromium_NextGEM_SingleCell_ATAC_ReagentKits_v1.1_UserGuide_RevD.pdf">10x CG000209 Rev D, Appendix pp. 49–50</a>')

CELL = feature("asap_cell", "cell_barcode", "whitelist", whitelist="10x Chromium scATAC v1.1 gel-bead barcode")
UBI = feature("asap_ubi", "umi", "random")
ANTIBODY = feature("asap_antibody", "feature_barcode", "whitelist",
                   whitelist="TotalSeq-A antibody barcodes (MOESM3 Supplementary Table 1)")
ATAC_I7 = feature("asap_atac_i7", "sample_index", "unknown")
ADT_I7 = feature("asap_adt_i7", "sample_index", "unknown")

# Article Methods / MOESM1 "Oligos": BOA, 3'-inverted-dT blocked.
BOA_HANDLE = nx.READ1_PRIMER                      # TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG
BOA_UBI = "NNNNNNNNNV"
BOA_POLY_T = "T" * 30
BOA = BOA_HANDLE + BOA_UBI + BOA_POLY_T
BOB = BOA_HANDLE + "TTGCTAGGACCGGCCTTAAAGC"
# RPI-x primer 3' arm; Methods: its 3' part is the TruSeq Small RNA handle present in TSA tags.
RPI_ARM = "GTGACTGGAGTTCCTTGGCACCCGAGAATTCCA"
TSA_HANDLE = RPI_ARM[12:]                         # CCTTGGCACCCGAGAATTCCA
D7_ARM = "GTGACTGGAGTTCAGACGTGTGC"
# CG000209 Rev D Appendix pp. 49–50.
BEAD_ARM = nx.READ1_PRIMER[:14]                   # TCGTCGGCAGCGTC
SI_PCR_B_FORWARD = il.P5[:22]                     # AATGATACGGCGACCACCGAGA
SI_REVERSE_ARM = revcomp(nx.INDEX1_PRIMER)[:15]   # GTCTCGTGGGCTCGG
assert BEAD_ARM == "TCGTCGGCAGCGTC" and SI_PCR_B_FORWARD == "AATGATACGGCGACCACCGAGA"
assert SI_REVERSE_ARM == "GTCTCGTGGGCTCGG" and TSA_HANDLE == "CCTTGGCACCCGAGAATTCCA"


def _cell_barcode():
    return Segment("cell barcode", "N" * 16, "cbc", placeholder=True, feature=CELL)


def bead_primer():
    return Construct([Segment("P5", il.P5, "p5"), _cell_barcode(),
                      Segment("partial Read 1N", BEAD_ARM, "r1")], name="scATAC v1.1 gel-bead primer")


def boa_state():
    return Construct([Segment("Read 1N handle", BOA_HANDLE, "r1"),
                      Segment("UBI (N9V)", BOA_UBI, "umi", placeholder=True, feature=UBI),
                      Segment("poly(dT) tag-annealing arm", BOA_POLY_T)], name="BOA /3InvdT/")


def atac_precursor():
    """CG000209 Rev D 'Linear Amplification DNA Product'."""
    return Construct([Segment("P5", il.P5, "p5"), _cell_barcode(),
                      Segment("Read 1N", nx.READ1_PRIMER, "r1"),
                      Segment("accessible genomic DNA", "X" * 42, placeholder=True),
                      Segment("Read 2N reverse complement", nx.INDEX1_PRIMER, "r2")],
                     name="ASAP-seq cell-barcoded ATAC fragment")


def atac_library():
    """CG000209 Rev D 'Sample Index PCR Product'."""
    return Construct([*atac_precursor().segments,
                      Segment("i7 reverse complement", "N" * 8, "cbc", placeholder=True, feature=ATAC_I7),
                      Segment("P7 reverse complement", il.P7_RC, "p7")], name="ASAP-seq ATAC library")


def _adt_core():
    """Bead-barcoded TSA tag: bead arm, BOA-derived handle/UBI/dT, tag barcode, handle."""
    return [Segment("P5", il.P5, "p5"), _cell_barcode(),
            Segment("Read 1N (from bead and BOA)", nx.READ1_PRIMER, "r1"),
            Segment("UBI (N9V)", BOA_UBI, "umi", placeholder=True, feature=UBI),
            Segment("BOA poly(dT)", BOA_POLY_T),
            Segment("antibody barcode reverse complement", "N" * 15, "cbc", placeholder=True,
                    feature=ANTIBODY, inferred=True),
            Segment("TSA small-RNA handle reverse complement", revcomp(TSA_HANDLE), "r2")]


def adt_precursor():
    return Construct(_adt_core(), name="ASAP-seq bead-barcoded TotalSeq-A tag")


def adt_library():
    core = _adt_core()[:-1]
    return Construct([*core, Segment("RPI-x arm reverse complement", revcomp(RPI_ARM), "r2"),
                      Segment("i7 reverse complement", "N" * 8, "cbc", placeholder=True, feature=ADT_I7),
                      Segment("P7 reverse complement", il.P7_RC, "p7")],
                     name="ASAP-seq TotalSeq-A antibody-tag library")


ATAC = atac_library()
ADT = adt_library()
ATAC_P = (sp.NEXTERA["R1"], sp.NEXTERA["I1"], sp.NEXTERA["I2"], sp.NEXTERA["R2"])
ADT_P = (sp.NEXTERA["R1"], sp.NEXTERA["I2"])
for _library, _primers in ((ATAC, ATAC_P), (ADT, ADT_P)):
    _problems = sp.verify(_library, _primers, required_roles=tuple(p.role for p in _primers))
    if _problems:
        raise ValueError("; ".join(_problems))

TITLE = "ASAP-seq — ATAC and surface-protein profiling"
NOTES = "01_asap-seq.html"
SUMMARY = ("Antibody-stained cells are fixed, permeabilized and tagmented; in the 10x scATAC GEM a "
           "3′-blocked bridge oligo templates extension of each antibody tag so the bead primer barcodes "
           "tags together with chromatin fragments, which are then recovered as separate libraries.")
CAVEAT = ("The article and its supplementary protocol print the BOA/BOB bridges (3′ inverted dT), RPI-x and "
          "D7xx index-primer families, and the reaction modifications. The scATAC constant arms, linear "
          "amplification product, SI-PCR Primer B and final ATAC library are transcribed from the historical "
          + GUIDE + ". The selected route uses the v1.1 gel-bead stock. The cited CG000168 Rev D "
          "documents a separate v1 bead stock with the same displayed constant arms. "
          "<strong>INFERRED:</strong> the TotalSeq-A conjugate sequence is not printed "
          "in the inspected sources; the antibody-tag library places the 15-nt MOESM3 barcode directly after the "
          "BOA poly(dT) and before the small-RNA handle named in Methods, omitting the conjugate's unresolved "
          "poly(A) length and any linker. The P5 primer used for tag PCR is named but not printed, and the "
          "acquired read cycles and tag-library Read 2/Index 1 primers are not stated in the inspected sources; "
          "no cycle counts are assigned. TotalSeq-B (BOB) and hashtag (D7xx) libraries are not drawn.")
ADT_LIMITATION = ("Read 2 and Index 1 primers for the small-RNA arm of the TotalSeq-A tag library are not "
                  "printed in the inspected sources, so their binding sites and antibody-barcode cycles are not asserted.")
FINAL_LIBRARIES = (
    ("ATAC library", ATAC, ATAC_P,
     "CG000209 Rev D Sample Index PCR product: the 10x barcode sits between P5 and Read 1N.",
     "Read 1N and Read 2N read the insert; the i5 read acquires the cell barcode."),
    ("Antibody-tag library", ADT, ADT_P,
     "INFERRED — TotalSeq-A/BOA tag library; antibody-barcode adjacency to the BOA poly(dT) is inferred.",
     "Read 1N reads the UBI then poly(T); the i5 read acquires the cell barcode."),
)


def oligos():
    return [
        "<b>BOA bridge, TotalSeq-A (Methods; MOESM1)</b> — 5′-" + BOA_HANDLE + BOA_UBI + BOA_POLY_T + "/3InvdT/-3′",
        "<b>BOB bridge, TotalSeq-B (Methods; MOESM1)</b> — 5′-" + BOB + "/3InvdT/-3′",
        "<b>RPI-x, TotalSeq-A tag index primer (Methods)</b> — 5′-" + il.P7 + "xxxxxxxx" + RPI_ARM + "-3′ (x: sample index)",
        "<b>D7xx_s, TotalSeq-B tag / hashtag index primer (Methods)</b> — 5′-" + il.P7 + "xxxxxxxx" + D7_ARM + "-3′ (x: sample index)",
        "<b>scATAC v1.1 gel-bead primer PN-2000210 (CG000209 Rev D)</b> — 5′-" + il.P5 + "-NNNNNNNNNNNNNNNN-" + BEAD_ARM + "-3′ (N16: cell barcode)",
        "<b>SI-PCR Primer B forward (CG000209 Rev D)</b> — 5′-" + SI_PCR_B_FORWARD + "-3′",
        "<b>Sample Index N reverse (CG000209 Rev D)</b> — 5′-" + il.P7 + "-NNNNNNNN-" + SI_REVERSE_ARM + "-3′",
    ]


def tag_strand(construct):
    scene = Scene()
    scene.strand("selected tag strand", construct.segments, label=construct.name)
    return scene


def _endpoint(g, prefix, template, final, primers, reviewed, *, forward_state, reverse_state,
              geometry=None, limitation="", first_extension=None):
    forward = g.input(prefix + "_forward", prefix + " indexing forward primer", MaterialKind.OLIGO,
                      state=forward_state, inferred=forward_state is None)
    reverse = g.input(prefix + "_reverse", prefix + " indexing reverse primer", MaterialKind.OLIGO,
                      state=reverse_state, inferred=reverse_state is None)
    polymerase = g.input(prefix + "_polymerase", prefix + " indexing polymerase", MaterialKind.CATALYST)
    if first_extension is not None:
        daughter = first_extension.product("INFERRED — RPI-x-initiated tag strand")
        first_copy = g.product(prefix + "_first_copy", daughter.name, MaterialKind.MOLECULAR,
                               state=tag_strand(daughter), chemical_state=daughter, inferred=True)
        copy_step = prefix + "_copy"
        g.react(copy_step, "INFERRED — make the first RPI-x copy in the source indexing PCR",
                StepKind.EXTENSION, ((template, InputRole.TEMPLATE), (reverse, InputRole.STRUCTURAL),
                                     (polymerase, InputRole.CATALYST)), (first_copy,),
                geometry=first_extension)
        reviewed.extend((copy_step, first_copy.id))
        template = first_copy
        geometry = PCRGeometry.unavailable(
            template.state, reason="This selected daughter was copied from the retained TSA tag by RPI-x. "
                                   "The companion P5 order and contact are unassigned for ASAP-seq TSA. "
                                   "The printed SI-PCR order is from the separate DOGMA-seq section.")
    indexed = g.product(prefix + "_indexed", "Indexed " + prefix + " library preparation",
                        MaterialKind.LIBRARY, state=final)
    g.react(prefix + "_pcr", "Index and amplify the " + prefix + " library", StepKind.PCR,
            ((template, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
             (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)), (indexed,), geometry=geometry)
    qc_source = ("Mimitou et al., published Methods, ASAP-seq library preparation, "
                 "VOR text lines 3401–3403")
    assays = (
        ("qubit", "Qubit dsDNA HS Assay Kit", "library concentration"),
        ("bioanalyzer", "Bioanalyzer 2100 High Sensitivity DNA chip", "library fragment profile"),
    )
    aliquots = tuple(g.product(prefix + "_" + key + "_aliquot", instrument + " analytical sample",
                               MaterialKind.QC, state=final)
                     for key, instrument, _ in assays)
    library = g.product(prefix + "_library", final.name, MaterialKind.LIBRARY, state=final)
    split = prefix + "_allocate_qc"
    g.react(split, "Separate QC aliquots from the " + prefix + " library",
            StepKind.SPLIT, ((indexed, InputRole.TEMPLATE),), (library, *aliquots), source=qc_source)
    g.declare_reviewed_scope((split,), qc_source)
    for (key, instrument, measurement), aliquot in zip(assays, aliquots):
        tag = prefix + "_" + key
        device = g.input(tag + "_instrument", instrument, MaterialKind.CONDITION, source=qc_source)
        result = g.product(tag + "_measurement", measurement + " measured", MaterialKind.QC)
        g.react(tag + "_measure", "Measure " + measurement + " with " + instrument,
                StepKind.GENERIC, ((aliquot, InputRole.TEMPLATE), (device, InputRole.CONDITION)),
                (result,), changes_molecule=False, source=qc_source)
        g.mark_terminal(Terminal(result.id, Disposition.QC, "Separate analytical sample."))
        g.declare_reviewed_scope((device.id, tag + "_measure"), qc_source)
    g.sequence(library, SequencingPlan(library=final, primers=tuple(primers),
                                       acquired_roles=tuple(p.role for p in primers), limitation=limitation))
    reviewed.extend((forward.id, reverse.id, polymerase.id, prefix + "_pcr", library.id))


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE)
    cells = g.input("cells", "single-cell suspension with surface epitopes and chromatin", MaterialKind.BIOLOGICAL,
                    state=molecule("ASAP-seq cells", (role("surface epitopes"), role("chromatin"))), primary=True)
    antibodies = g.input("antibodies", "TotalSeq-A/-B oligo-conjugated antibodies after Fc block", MaterialKind.SELECTION,
                         inferred=True, source=SOURCE + " (conjugate sequences not printed; MOESM3 lists barcodes)")
    stained = g.product("stained", "stained cells retaining antibody-derived tags", MaterialKind.MOLECULAR,
                        state=molecule("stained cells", (role("antibody tags"), role("chromatin"))))
    unbound = g.product("unbound", "unbound antibody conjugates", MaterialKind.WASTE)
    g.react("stain", "Stain cells, then wash three times", StepKind.BINDING,
            ((cells, InputRole.TEMPLATE), (antibodies, InputRole.SELECTION)), (stained, unbound))
    g.discard(unbound, "removed in the three staining-buffer washes")
    fixative = g.input("fixative", "1% formaldehyde 10 min RT, glycine quench", MaterialKind.CONDITION)
    fixed = g.product("fixed", "fixed stained cells", MaterialKind.MOLECULAR, state=stained.state)
    g.react("fix", "Fix stained cells", StepKind.CROSS_LINKING, ((stained, InputRole.TEMPLATE), (fixative, InputRole.CONDITION)),
            (fixed,), changes_molecule=False)
    lysis = g.input("lysis", "LLL (mtDNA retained) or OMNI lysis buffer on ice", MaterialKind.CONDITION)
    permeable = g.product("permeabilized", "permeabilized fixed cells in Diluted Nuclei Buffer", MaterialKind.MOLECULAR,
                          state=stained.state)
    g.react("permeabilize", "Permeabilize fixed cells (optional intracellular staining follows)", StepKind.PERMEABILIZATION,
            ((fixed, InputRole.TEMPLATE), (lysis, InputRole.CONDITION)), (permeable,), changes_molecule=False)
    transposome = g.input("transposome", "10x scATAC Transposition Mix", MaterialKind.ADAPTER, inferred=True,
                          source=GUIDE + " (Read 1N/Read 2N ends printed; loaded-complex state undeclared here)")
    tn5 = g.input("tn5", "Tn5 transposase", MaterialKind.CATALYST)
    tagged = g.product("tagged", "cells with tagmented chromatin and antibody tags", MaterialKind.MOLECULAR,
                       state=molecule("tagmented stained cells", (role("antibody tags"), role("Read 1N/Read 2N tagmented chromatin"))))
    other_tagment = g.product("other_tagmentation", "Other tagmentation product classes", MaterialKind.MOLECULAR)
    g.react("tagment", "Tagment accessible chromatin (10x step 1)", StepKind.TAGMENTATION,
            ((permeable, InputRole.TEMPLATE), (transposome, InputRole.STRUCTURAL), (tn5, InputRole.CATALYST)),
            (tagged, other_tagment))
    g.mark_terminal(Terminal(other_tagment.id, Disposition.UNRESOLVED,
                             "Physical recovery of the other tagmentation classes is open."))
    droplets = g.input("droplets", "10x scATAC GEM partitioning", MaterialKind.CONDITION)
    occupied = g.product("occupied", "GEMs with cell, bead, barcoding mix and bridge", MaterialKind.MOLECULAR, state=tagged.state)
    other_gems = g.product("other_gems", "Empty or multiply occupied GEM classes", MaterialKind.MOLECULAR)
    g.react("partition", "Partition cells with gel beads and barcoding mix", StepKind.PARTITION,
            ((tagged, InputRole.TEMPLATE), (droplets, InputRole.CONDITION)), (occupied, other_gems), changes_molecule=False)
    g.mark_terminal(Terminal(other_gems.id, Disposition.UNRESOLVED,
                             "The source does not assign a physical recovery path for these classes."))
    bridge = g.input("bridge", "0.5 µl 1 µM BOA (and/or BOB) 3′-inverted-dT bridge in barcoding mix", MaterialKind.OLIGO,
                     state=boa_state(), source=SOURCE + " (Methods; MOESM1 Oligos)")
    bead = g.input("bead_primer", "scATAC v1.1 gel-bead primer PN-2000210", MaterialKind.OLIGO, state=bead_primer(), source=GUIDE)
    polymerase = g.input("gem_polymerase", "10x barcoding enzyme", MaterialKind.CATALYST)
    barcoded = g.product("barcoded", "cell-barcoded ATAC fragments and bridge-extended antibody tags", MaterialKind.MOLECULAR,
                         state=molecule("barcoded pool", (role("cell-barcoded ATAC fragments"), role("cell-barcoded TSA tags"))))
    g.react("gem_barcoding", "40°C 5 min bridge annealing, 72°C extension, 12-cycle linear barcoding", StepKind.EXTENSION,
            ((occupied, InputRole.TEMPLATE), (bridge, InputRole.STRUCTURAL), (bead, InputRole.STRUCTURAL),
             (polymerase, InputRole.CATALYST)), (barcoded,))
    silane = g.input("silane", "silane bead cleanup, 43.5 µl elution; 3 µl set aside", MaterialKind.SELECTION)
    eluate = g.product("eluate", "silane eluate", MaterialKind.MOLECULAR, state=barcoded.state)
    silane_waste = g.product("silane_waste", "GEM reagents not bound to silane beads", MaterialKind.WASTE)
    g.react("silane_cleanup", "Break GEMs and purify with silane beads", StepKind.CLEANUP,
            ((barcoded, InputRole.TEMPLATE), (silane, InputRole.SELECTION)), (eluate, silane_waste), changes_molecule=False)
    g.discard(silane_waste, "removed with the silane supernatant")
    set_aside = g.product("silane_tag_aliquot", "Silane eluate aliquot reserved for tag PCR",
                          MaterialKind.MOLECULAR, state=eluate.state)
    bulk = g.product("spri_input", "Silane eluate portion for 1.2× SPRI",
                     MaterialKind.MOLECULAR, state=eluate.state)
    g.react("silane_split", "Set aside the silane aliquot before SPRI",
            StepKind.SPLIT, ((eluate, InputRole.TEMPLATE),), (bulk, set_aside))
    spri = g.input("spri", "1.2× SPRI", MaterialKind.SELECTION)
    atac = g.product("atac_branch", "1.2× SPRI-bound ATAC fraction",
                     MaterialKind.MOLECULAR, state=atac_precursor())
    sup = g.product("spri_supernatant", "Saved 1.2× SPRI supernatant",
                    MaterialKind.MOLECULAR)
    g.react("spri_split", "Separate the ATAC bead fraction from the saved supernatant",
            StepKind.SELECTION, ((bulk, InputRole.TEMPLATE), (spri, InputRole.SELECTION)),
            (atac, sup), changes_molecule=False)
    add_beads = g.input("tag_spri", "Additional SPRI beads to bring the saved supernatant to 2.0×",
                        MaterialKind.SELECTION)
    recovered_tags = g.product("post_spri_tags", "Eluate from the 2.0× SPRI beads",
                               MaterialKind.MOLECULAR, state=adt_precursor())
    unretained = g.product("tag_spri_waste", "Removed supernatant and wash fractions",
                           MaterialKind.WASTE)
    g.react("tag_recovery", "Recover short tag products from the saved supernatant",
            StepKind.CLEANUP, ((sup, InputRole.TEMPLATE), (add_beads, InputRole.SELECTION)),
            (recovered_tags, unretained))
    g.discard(unretained, "Removed during recovery and washing of the 2.0× beads.")
    selected_tag = adt_precursor()
    adt = g.product("adt_branch", "Representative tag strand in the combined indexing input",
                    MaterialKind.MOLECULAR, state=tag_strand(selected_tag),
                    chemical_state=selected_tag, inferred=True)
    g.react("pool_tags", "Combine the short-tag eluate with the reserved silane aliquot",
            StepKind.POOL, ((recovered_tags, InputRole.TEMPLATE), (set_aside, InputRole.TEMPLATE)),
            (adt,))
    g.annotate(Highlight("pool_tags", "Source options for the tag indexing input",
        "The selected source route combines the set-aside SILANE eluate and the "
        "short-tag SPRI eluate. The study also reports using either fraction alone. "
        "The TotalSeq-A vendor describes a distinct poly(A)-bearing reagent format; "
        "the selected study's antibody members and full purchased oligo modifications "
        "remain defined only where the study supports them."))
    reviewed = ["cells", "antibodies", "stain", "fixative", "fix", "lysis", "permeabilize", "transposome", "tn5",
                "tagment", "droplets", "partition", "bridge", "bead_primer", "gem_polymerase", "gem_barcoding",
                "silane", "silane_cleanup", "silane_split", "spri", "spri_split",
                "tag_spri", "tag_recovery", "pool_tags"]
    si_forward = PCRPrimer("SI-PCR Primer B forward", SI_PCR_B_FORWARD, anneal_nt=len(SI_PCR_B_FORWARD))
    si_reverse = PCRPrimer("Sample Index N reverse", il.P7 + "N" * 8 + SI_REVERSE_ARM, anneal_nt=len(SI_REVERSE_ARM))
    _endpoint(g, "atac", atac, ATAC, ATAC_P, reviewed,
              forward_state=Construct([Segment("SI-PCR Primer B forward", SI_PCR_B_FORWARD, "p5")]),
              reverse_state=Construct([Segment("P7", il.P7, "p7"),
                                       Segment("i7 index", "N" * 8, "cbc", placeholder=True, feature=ATAC_I7),
                                       Segment("partial Read 2N", SI_REVERSE_ARM, "r2")]),
              geometry=PCRGeometry.exact(atac.state, si_forward, si_reverse,
                                         statement="CG000209 Rev D Appendix pp. 49–50 prints SI-PCR Primer B and Sample Index N primers."))
    rpi = Construct([Segment("P7", il.P7, "p7"),
                     Segment("i7 index", "N" * 8, "cbc", placeholder=True, feature=ADT_I7),
                     Segment("RPI-x arm", RPI_ARM, "r2")], name="RPI-x")
    first_copy = PrimerExtension(
        selected_tag, rpi, len(TSA_HANDLE),
        "The printed RPI-x 3′ end matches the TSA small-RNA handle on the representative tag.",
    )
    _endpoint(g, "adt", adt, ADT, ADT_P, reviewed, forward_state=None,
              reverse_state=rpi,
              first_extension=first_copy, limitation=ADT_LIMITATION)
    g.declare_reviewed_scope(reviewed, SOURCE)
    return g.require_publishable()
