"""Flyamer et al. 2017 single-nucleus Hi-C chemistry."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from chemdraw import Construct, Scene, Segment, feature, revcomp
import illumina as il
import seqprimers as sp
from restriction import DPNII
from single_cell_hic import ContactWorkflow
from protocol_graph import (DepositedReadLayout, Disposition, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, StepKind, Terminal)
from protocol_model import molecule, role
WORKFLOW = ContactWorkflow("snHi-C", DPNII, "before fixation", "none", "MDA")
TITLE = "snHi-C — DpnII contact ligation followed by MDA"
NOTES = "01_snhi-c.html"
CITATION = 'Defining source: <a href="https://doi.org/10.1038/nature21711">Flyamer et al., <i>Nature</i> (2017)</a>.'
SUPPLEMENT = "Flyamer et al. published Supplementary Methods, Single-nucleus Hi-C on mouse oocytes and zygotes"
SERVICE_RECORD = "Flyamer et al. author-submitted GSM2110049 extraction protocol, GSE80006"
PRONUCLEUS_DEPOSIT = DepositedReadLayout(
    "SRR3344116", (("Read 1", 125), ("Read 2", 125)),
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR3344116&rettype=full&retmode=xml",
)
ARCHIVE_SAMPLE_INDEX_LABEL = "GTGAAA"
LANE_PEER_SAMPLE_INDEX_LABEL = "GATCAG"
LANE_PEER_ARCHIVE_URL = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=2415776&retmode=xml"
)
SEQUENCING_UNAVAILABLE = (
    "The pronucleus record identifies a VBCF Solexa DNA preparation with NEB reagents. "
    "The TruSeq Read 1, Index 1 and Read 2 contacts are inferred from the facility default "
    "TruSeq adapters. The index recipe and executed index cycles remain unassigned."
)
FACILITY_ADAPTERS = (
    "VBCF Forskalle request guide (2014): “Default: TrueSeq (our adaptors)” with 48 TruSeq "
    "barcodes; archived VBCF sample-preparation guide: end repair, dA tailing, adapter "
    "ligation and PCR enrichment. Arms drawn from Illumina Adapter Sequences (TruSeq LT) "
    "as standard vendor chemistry."
)
I7 = feature("snhic_i7", "sample_index", "unknown",
             note="Archive filename label GTGAAA equals the six-base TruSeq LT Index 19 word; "
                  "the executed index, its full adapter interval and acquisition are unassigned")
INDEX_PLACEHOLDER_NT = 6
P5_OUTER = il.TRUSEQ_P5_FULL[:-len(il.TRUSEQ_READ1)]
SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["R2"])
READ_LENGTHS = {"Read 1": 125, "Read 2": 125}


def contact_product():
    return WORKFLOW.junction()


def final_library(retained_contact=None):
    if retained_contact is None:
        retained_contact = contact_product()
    library = Construct([
        Segment("P5 adapter end", P5_OUTER, "p5", inferred=True),
        Segment("Read 1 site", il.TRUSEQ_READ1, "r1", inferred=True),
        *retained_contact,
        Segment("insert-derived dA", "A", inferred=True),
        Segment("Index 1 / Read 2 arm", il.CANONICAL_ARM_READ2, "r2", inferred=True),
        Segment("i7 sample index", "I" * INDEX_PLACEHOLDER_NT, "cbc", placeholder=True,
                inferred=True, feature=I7),
        Segment("P7 adapter end", il.P7_RC, "p7", inferred=True),
    ], name="Representative pronucleus library carrying a DpnII contact (inferred TruSeq arms)")
    errors = sp.verify(library, SEQ_PRIMERS, required_roles=("Read 1", "Index 1 (i7)", "Read 2"))
    if errors:
        raise ValueError("invalid snHi-C library: " + "; ".join(errors))
    return library


def facility_adapter_scene():
    """Standard TruSeq single-index Y adapter, the inferred VBCF default (both strands 5′→3′)."""
    universal = (
        Segment("P5 adapter end", P5_OUTER, "p5", inferred=True),
        Segment("Read 1 fork", il.TRUSEQ_READ1[:-len(il.STEM) - 1], "r1", inferred=True),
        Segment("Read 1 stem", il.STEM_COMPLEMENT, "r1", inferred=True),
        Segment("adapter 3′ dT", "T", "r1", inferred=True),
    )
    indexed = (
        Segment("indexed-arm stem", il.STEM, "r2", inferred=True),
        Segment("Read 2 / index-primer fork", il.CANONICAL_ARM_READ2[len(il.STEM):], "r2", inferred=True),
        Segment("i7 sample index", "I" * INDEX_PLACEHOLDER_NT, "cbc", placeholder=True,
                inferred=True, feature=I7),
        Segment("P7 adapter end", il.P7_RC, "p7", inferred=True),
    )
    sc = Scene()
    sc.strand("universal strand", universal, label="INFERRED — TruSeq universal adapter strand")
    sc.anneal("indexed strand", indexed, to="universal strand",
              pair=("indexed-arm stem", "Read 1 stem"), mod5="P",
              unpaired=("Read 2 / index-primer fork", "i7 sample index", "P7 adapter end"),
              label="INFERRED — TruSeq indexed adapter strand")
    return sc


def cut_contact_ends(digest):
    """Show two representative DpnII fragments before their ends are joined."""
    scene = Scene()
    left = Segment("locus A duplex", digest.left_flank, placeholder=True)
    right = Segment("locus B duplex", digest.right_flank, placeholder=True)
    left_pair = Segment("locus A complement", left.top, placeholder=True)
    right_pair = Segment("locus B complement", right.top, placeholder=True)
    left_tip = Segment("locus A 5′ cohesive end", revcomp(digest.enzyme.overhang))
    right_tip = Segment("locus B 5′ cohesive end", digest.enzyme.overhang)
    scene.strand("locus A top", [left])
    scene.anneal("locus A bottom", [left_tip, left_pair], to="locus A top",
                 pair=(left_pair.name, left.name), unpaired=(left_tip.name,))
    scene.overhang("locus A bottom", left_tip.name, polarity="5-prime", owner="substrate")
    scene.strand("locus B top", [right_tip, right])
    scene.anneal("locus B bottom", [right_pair], to="locus B top",
                 pair=(right_pair.name, right.name))
    scene.overhang("locus B top", right_tip.name, polarity="5-prime", owner="substrate")
    return scene


def sealed_contact():
    parts = list(contact_product())
    scene = Scene.duplex(parts, label="Representative sealed DpnII contact")
    scene.junction("top", parts[0].name, parts[1].name, "Seal at the top-strand nick")
    scene.junction("bottom", parts[2].name + "'", parts[1].name + "'",
                   "Seal at the opposite-strand nick")
    return scene


def amplified_material(*, fragmented=False):
    if fragmented:
        return Scene.duplex(list(contact_product()), label="Representative sheared contact duplex")
    sc = Scene()
    sc.strand("contact-bearing member", list(contact_product()),
              label="Representative strand from the MDA mixture carrying a copied contact")
    return sc


def protocol_graph() -> ProtocolGraph:
    """Single nuclei are isolated before DpnII digestion and phi29 amplification."""
    g = ProtocolGraph(TITLE, authority=CITATION)
    nuclei = g.input("nuclei", "prepared individual nuclei", MaterialKind.BIOLOGICAL,
                     state=molecule("chromatin nuclei", (role("chromosomal DNA"),)),
                     primary=True)
    isolation = g.input("isolation", "single-nucleus isolation", MaterialKind.CONDITION)
    single = g.product("single", "one isolated nucleus", MaterialKind.MOLECULAR,
                       state=nuclei.state)
    excluded = g.product("excluded", "other nuclei", MaterialKind.WASTE)
    g.react("isolate", "Isolate one nucleus for the individual digestion route",
            StepKind.SAMPLING,
            ((nuclei, InputRole.TEMPLATE), (isolation, InputRole.CONDITION)),
            (single, excluded), changes_molecule=False)
    g.discard(excluded, "outside the retained single-nucleus reaction")
    fixative = g.input("formaldehyde", "Formaldehyde", MaterialKind.CONDITION, source=SUPPLEMENT)
    fixed = g.product("fixed_nucleus", "isolated pronucleus after fixation",
                      MaterialKind.MOLECULAR, state=nuclei.state)
    g.react("fix", "Fix the isolated pronucleus", StepKind.GENERIC,
            ((single, InputRole.TEMPLATE), (fixative, InputRole.CONDITION)), (fixed,),
            changes_molecule=False, source=SUPPLEMENT)
    m2 = g.input("m2_fixation_wash", "Complete M2 medium", MaterialKind.CONDITION,
                 source=SUPPLEMENT)
    stopped = g.product("washed_fixed_nucleus", "Fixed pronucleus washed out of formaldehyde",
                        MaterialKind.MOLECULAR, state=fixed.state)
    g.react("stop_fixation", "Wash the fixed pronucleus through complete M2",
            StepKind.QUENCHING, ((fixed, InputRole.TEMPLATE), (m2, InputRole.CONDITION)),
            (stopped,), changes_molecule=False, source=SUPPLEMENT)
    lysis = g.input("lysis_and_sds", "Lysis buffer, PBS wash and SDS incubation",
                   MaterialKind.CONDITION, source=SUPPLEMENT)
    permeabilized = g.product("permeabilized_nucleus", "permeabilized pronucleus",
                               MaterialKind.MOLECULAR, state=stopped.state)
    g.react("permeabilize", "Permeabilize the fixed pronucleus", StepKind.GENERIC,
            ((stopped, InputRole.TEMPLATE), (lysis, InputRole.CONDITION)), (permeabilized,),
            changes_molecule=False, source=SUPPLEMENT)
    restriction_wash = g.input("dpnii_buffer_wash", "DpnII restriction buffer with BSA before enzyme addition",
                               MaterialKind.CONDITION, source=SUPPLEMENT)
    prepared = g.product("dpnii_ready_nucleus", "Individual nucleus transferred into DpnII buffer",
                         MaterialKind.MOLECULAR, state=permeabilized.state, source=SUPPLEMENT)
    wash_liquid = g.product("dpnii_wash_left_behind", "DpnII buffer wash liquid left in the previous well",
                            MaterialKind.WASTE, source=SUPPLEMENT)
    g.react("wash_before_dpnii", "Wash the permeabilized nucleus in DpnII buffer before digestion",
            StepKind.CLEANUP, ((permeabilized, InputRole.TEMPLATE), (restriction_wash, InputRole.CONDITION)),
            (prepared, wash_liquid), changes_molecule=False, source=SUPPLEMENT)
    g.discard(wash_liquid, "Remains in the wash well when the nucleus moves into the digest.")
    dpnii = g.input("dpnii", "DpnII", MaterialKind.CATALYST)
    digest = WORKFLOW.digest()
    digested = g.product("digested", "DpnII-cut chromatin", MaterialKind.MOLECULAR,
                         state=cut_contact_ends(digest), chemical_state=digest)
    g.react("digest", "Digest single-nucleus chromatin with DpnII",
            StepKind.DIGESTION,
            ((prepared, InputRole.TEMPLATE), (dpnii, InputRole.CATALYST)), (digested,))
    washed = digested
    for key, label in (("pbs", "PBS"), ("ligation_buffer", "ligation buffer")):
        buffer = g.input(f"{key}_wash_condition", label, MaterialKind.CONDITION)
        retained = g.product(f"{key}_washed_nucleus", f"Individual nucleus after {label} wash",
                             MaterialKind.MOLECULAR, state=washed.state)
        wash = g.product(f"{key}_wash_discard", f"Removed {label} wash liquid",
                         MaterialKind.WASTE)
        g.react(f"wash_in_{key}", f"Transfer the digested nucleus through {label}",
                StepKind.CLEANUP, ((washed, InputRole.TEMPLATE), (buffer, InputRole.CONDITION)),
                (retained, wash), changes_molecule=False)
        g.discard(wash, "Left behind when the individual nucleus moves to the next well.")
        washed = retained
    ligase = g.input("contact_ligase", "T4 DNA ligase (Thermo Scientific)",
                     MaterialKind.CATALYST)
    contacts = g.product("contacts", "unselected DpnII contact products",
                         MaterialKind.MOLECULAR, state=sealed_contact())
    g.react("contact_ligation", "Proximity-ligate compatible DpnII ends",
            StepKind.PROXIMITY_LIGATION,
            ((washed, InputRole.TEMPLATE), (ligase, InputRole.CATALYST)),
            (contacts,))
    phi29 = g.input("phi29", "GenomiPhi V2 phi29 strand-displacing polymerase",
                    MaterialKind.CATALYST)
    hexamers = g.input("mda_hexamers", "GenomiPhi V2 random hexamer primer pool",
                      MaterialKind.OLIGO,
                      state=molecule("representative random primer", (
                          Segment("random hexamer", "N" * 6, placeholder=True),
                      )))
    mda_incubation = g.input("mda_incubation", "Cited GenomiPhi V2 amplification: 30°C for 4 h, then 65°C for 10 min for enzyme inactivation", MaterialKind.CONDITION)
    decrosslinking = g.input("decrosslinking", "Study modification: 65°C for 14–16 h for decrosslinking; the oocyte/zygote Methods do not state at which point of the GenomiPhi workflow it is inserted (the separate MEL-cell branch incubates nuclei in sample buffer before amplification)", MaterialKind.CONDITION)
    amplified = g.product("amplified", "whole-genome MDA contact mixture",
                          MaterialKind.MOLECULAR, state=amplified_material(), inferred=True)
    g.react("mda", "Amplify the entire single-nucleus ligation mixture",
            StepKind.EXTENSION,
            ((contacts, InputRole.TEMPLATE), (hexamers, InputRole.STRUCTURAL), (phi29, InputRole.CATALYST),
             (mda_incubation, InputRole.CONDITION), (decrosslinking, InputRole.CONDITION)),
            (amplified,))
    ampure = g.input("ampure", "AMPure XP post-MDA cleanup", MaterialKind.SELECTION)
    recovered = g.product("recovered", "cleaned MDA products", MaterialKind.MOLECULAR, state=amplified.state)
    mda_waste = g.product("mda_waste", "post-MDA cleanup flow-through and washes; composition unassigned", MaterialKind.WASTE)
    g.react("mda_cleanup", "Clean MDA products with AMPure XP", StepKind.CLEANUP,
            ((amplified, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)), (recovered, mda_waste), changes_molecule=False)
    g.discard(mda_waste, "removed during AMPure cleanup")
    measured = g.product("measured", "cleaned MDA DNA retained for sonication",
                         MaterialKind.MOLECULAR, state=recovered.state)
    qc = g.product("nanodrop_qc", "NanoDrop analytical sample", MaterialKind.QC)
    g.react("measure", "Allocate a sample of cleaned MDA DNA for NanoDrop",
            StepKind.SPLIT, ((recovered, InputRole.TEMPLATE),), (measured, qc), changes_molecule=False)
    concentration = g.product("nanodrop_concentration", "NanoDrop concentration used to select the sonication input",
                              MaterialKind.CONDITION)
    qc_sample = g.product("nanodrop_measured_sample", "MDA aliquot after NanoDrop measurement", MaterialKind.QC)
    g.react("read_nanodrop", "Measure the cleaned MDA aliquot on the NanoDrop 1000",
            StepKind.GENERIC, ((qc, InputRole.TEMPLATE),), (concentration, qc_sample), changes_molecule=False)
    g.mark_terminal(Terminal(qc_sample.id, Disposition.QC, "Source NanoDrop measurement"))
    selected = g.product("sonication_input", "up to 1 µg of quantified DNA for sonication",
                         MaterialKind.MOLECULAR, state=measured.state)
    remainder = g.product("sonication_remainder", "possible untransferred DNA if yield exceeds 1 µg",
                          MaterialKind.MOLECULAR, state=measured.state)
    allocation = g.input("sonication_allocation", "Allocate 1 µg of quantified DNA or the full yield if lower",
                         MaterialKind.CONDITION)
    g.react("select_sonication_input", "Select the quantified DNA for sonication",
            StepKind.SPLIT, ((measured, InputRole.TEMPLATE), (concentration, InputRole.CONDITION),
                            (allocation, InputRole.CONDITION)), (selected, remainder))
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                             "Existence and later use of the remainder depend on yield"))
    sonication_buffer = g.input("sonication_buffer", "Tris–HCl, EDTA and SDS sonication buffer",
                                MaterialKind.CONDITION)
    diluted = g.product("diluted_sonication_input", "Selected MDA DNA diluted for sonication",
                        MaterialKind.MOLECULAR, state=selected.state)
    g.react("dilute_for_sonication", "Dilute selected MDA DNA in sonication buffer",
            StepKind.GENERIC, ((selected, InputRole.TEMPLATE), (sonication_buffer, InputRole.CONDITION)),
            (diluted,), changes_molecule=False)
    sonication = g.input("sonication", "sonication", MaterialKind.CONDITION)
    fragmented = g.product("fragmented", "sonicated MDA DNA", MaterialKind.MOLECULAR,
                           state=amplified_material(fragmented=True), inferred=True)
    g.react("sonicate", "Sonicate cleaned MDA DNA", StepKind.FRAGMENTATION,
            ((diluted, InputRole.TEMPLATE), (sonication, InputRole.CONDITION)), (fragmented,))
    cleanup = g.input("cleanup", "AMPure XP or QIAquick cleanup (source alternatives)", MaterialKind.SELECTION)
    cleaned = g.product("cleaned", "cleaned sonicated DNA", MaterialKind.MOLECULAR, state=fragmented.state)
    fragment_waste = g.product("fragment_waste", "post-sonication cleanup flow-through and washes; composition unassigned", MaterialKind.WASTE)
    g.react("fragment_cleanup", "Clean sonicated DNA", StepKind.CLEANUP,
            ((fragmented, InputRole.TEMPLATE), (cleanup, InputRole.SELECTION)), (cleaned, fragment_waste), changes_molecule=False)
    g.discard(fragment_waste, "removed during cleanup")
    facility = g.input("vbcf_ngs_unit", "Vienna BioCenter Core Facilities NGS Unit",
                       MaterialKind.CONDITION, source=SUPPLEMENT)
    core_submission = g.product("vbcf_submission", "Purified sonicated DNA received at VBCF",
                                MaterialKind.MOLECULAR, state=cleaned.state)
    g.react("transfer_to_vbcf", "Submit purified sonicated DNA to the VBCF NGS Unit",
            StepKind.GENERIC, ((cleaned, InputRole.TEMPLATE), (facility, InputRole.CONDITION)),
            (core_submission,), changes_molecule=False, source=SUPPLEMENT)
    final = final_library(core_submission.state.strands["top"].segs)
    library = g.product("library", "VBCF library with the reported 300–1300 bp selection",
                        MaterialKind.LIBRARY, state=final, inferred=True, source=SUPPLEMENT)
    window = g.input("library_size_window", "Reported VBCF 300–1300 bp selection interval",
                     MaterialKind.SELECTION, source=SUPPLEMENT)
    service_stock = g.input("vbcf_neb_reagents", "VBCF standard Solexa preparation uses NEB reagents",
                            MaterialKind.CONDITION, source=SERVICE_RECORD)
    facility_adapters = g.input("vbcf_truseq_adapters",
                                "VBCF default TruSeq adapters (inferred single-index TruSeq arms)",
                                MaterialKind.ADAPTER, state=facility_adapter_scene(),
                                inferred=True, source=FACILITY_ADAPTERS)
    g.react("library_prep", "Prepare the Illumina library at VBCF using the reported size window",
            StepKind.MAGIC, ((core_submission, InputRole.TEMPLATE), (facility_adapters, InputRole.STRUCTURAL),
                             (service_stock, InputRole.CONDITION), (window, InputRole.SELECTION)), (library,),
            source=f"{SUPPLEMENT} and {SERVICE_RECORD}",
            reason="The sources report the resulting library and the 300–1300 bp selection. The facility "
                   "default TruSeq arms are drawn as inferred; the archive label matches a TruSeq LT index. "
                   "The individual facility reactions, adapter lot, and stage and medium of selection remain unresolved.")
    g.declare_reviewed_scope((fixative.id, "fix", m2.id, "stop_fixation", lysis.id, "permeabilize",
                              restriction_wash.id, "wash_before_dpnii",
                              facility.id, "transfer_to_vbcf", core_submission.id, window.id,
                              "read_nanodrop"), SUPPLEMENT)
    g.declare_reviewed_scope((service_stock.id,), SERVICE_RECORD)
    g.declare_reviewed_scope((facility_adapters.id,), FACILITY_ADAPTERS)
    peers = g.input("peer_cell_libraries", "Prepared libraries from other nuclei on the lane",
                    MaterialKind.MOLECULAR, source=SUPPLEMENT)
    lane_pool = g.product("lane_pool", "Multiplexed HiSeq lane pool (10–24 nuclei)",
                          MaterialKind.LIBRARY, state=library.state, inferred=True, source=SUPPLEMENT)
    g.react("pool_for_lane", "Pool independent single-nucleus libraries for the HiSeq lane",
            StepKind.POOL, ((library, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)),
            (lane_pool,), changes_molecule=False, source=SUPPLEMENT)
    hi_seq = g.input("hi_seq", "Illumina HiSeq 2500 v4", MaterialKind.CONDITION, source=SUPPLEMENT)
    loaded = g.product("sequenced_lane_library", "Pronucleus library in the sequenced lane pool",
                       MaterialKind.LIBRARY, state=lane_pool.state, inferred=True, source=SUPPLEMENT)
    g.react("sequence_lane", "The lane pool goes to the HiSeq 2500 v4", StepKind.GENERIC,
            ((lane_pool, InputRole.TEMPLATE), (hi_seq, InputRole.CONDITION)), (loaded,),
            changes_molecule=False, source=SUPPLEMENT)
    g.sequence(loaded, SequencingPlan(library=final, primers=SEQ_PRIMERS,
                                     acquired_roles=("Read 1", "Read 2"),
                                     unassigned_roles=("Index 1 (i7)",),
                                     read_lengths=READ_LENGTHS, limitation=SEQUENCING_UNAVAILABLE,
                                     deposited_reads=(PRONUCLEUS_DEPOSIT,)))
    g.declare_reviewed_scope(("peer_cell_libraries", "pool_for_lane", "lane_pool", "hi_seq",
                              "sequence_lane", "sequenced_lane_library"), SUPPLEMENT)
    g.declare_reviewed_scope((
        "nuclei", "isolation", "isolate", "dpnii", "digest", "pbs_wash_condition", "wash_in_pbs",
        "ligation_buffer_wash_condition", "wash_in_ligation_buffer", "contact_ligase", "contact_ligation",
        "phi29", "mda_hexamers", "mda_incubation", "decrosslinking", "mda", "ampure", "mda_cleanup",
        "measure", "sonication_allocation", "select_sonication_input", "sonication_buffer", "dilute_for_sonication", "sonication",
        "sonicate", "cleanup", "fragment_cleanup", "library_prep", "library",
    ), CITATION)
    return g.require_publishable()
