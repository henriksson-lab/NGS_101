"""Flyamer et al. 2017 single-nucleus Hi-C chemistry."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from chemdraw import Scene, Segment, revcomp
from restriction import DPNII
from single_cell_hic import ContactWorkflow, unresolved_illumina_library
from protocol_graph import (DepositedReadLayout, Disposition, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, StepKind, Terminal)
from protocol_model import molecule, role
WORKFLOW = ContactWorkflow("snHi-C", DPNII, "before fixation", "none", "MDA")
TITLE = "snHi-C — DpnII contact ligation followed by MDA"
NOTES = "01_snhi-c.html"
CITATION = 'Defining source: <a href="https://doi.org/10.1038/nature21711">Flyamer et al., <i>Nature</i> (2017)</a>.'
SUMMARY = "This view follows the isolated-zygote-pronucleus branch: pronuclei are extracted before fixation; DpnII contacts are ligated without biotin enrichment and whole molecules are amplified by phi29 MDA."
STEPS = (("Isolate and fix nuclei", "Prepare intact single nuclei before the restriction reaction."),
         ("Digest and ligate", "DpnII cuts GATC; compatible chromatin ends are proximity-ligated without biotin fill-in."),
         ("Decrosslink and amplify", "The GenomiPhi V2 workflow includes overnight decrosslinking. The supplement leaves its placement within the workflow unspecified."),
         ("MDA then library prep", "Amplify with phi29 multiple-displacement amplification and convert amplified DNA to an indexed sequencing library."))
READOUT = "Paired reads identify restriction fragments; computational filtering distinguishes contact ligations from other MDA products."
PRONUCLEUS_DEPOSIT = DepositedReadLayout(
    'SRR3344116', (('Read 1', 125), ('Read 2', 125)),
    'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR3344116&rettype=full&retmode=xml',
)
JUNCTION_CAPTION = "A DpnII-compatible contact product. Unlike biotin Hi-C, this protocol does not select a filled, marked junction. The labels mark the two sealed bonds."
LIBRARY_CAPTION = "The contact product passes through MDA, AMPure cleanup, sonication and a second AMPure or QIAquick cleanup before VBCF library preparation with 300–1300 bp size selection. Exact adapter assignment remains unresolved."
LIBRARY_CAVEAT = "INFERRED — the GSM2110049 pronucleus record identifies the VBCF standard Solexa DNA preparation with NEB reagents. The kit, adapter and PCR details remain unresolved. The selected mouse route shows the GenomiPhi V2 option. Whole-zygote preparation is a separate source branch, with nuclei extracted after SDS treatment."
SEQUENCING_UNAVAILABLE = "The source specifies 2 × 125-bp HiSeq 2500 sequencing ; the exact preparation and primer assignment have not been established in this bounded pass."
READ_LENGTHS = {"Read 1": 125, "Read 2": 125}
REQUIRED_ROLES = ("Read 1", "Read 2")
def contact_product(): return WORKFLOW.junction()
def final_library(): return unresolved_illumina_library(contact_product(), "snHi-C MDA-derived library", indexed=None)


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
    sc = Scene()
    sc.strand("contact-bearing member", list(contact_product()), label=(
        "Representative daughter fragment retaining a contact junction"
        if fragmented else "Representative contact-bearing MDA daughter strand"
    ))
    sc.strand("other amplified material", [
        role("other amplified fragments and uncertain native products"
             if fragmented else "other displacement products and original template material"),
    ], label="Separate molecular classes")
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
    dpnii = g.input("dpnii", "DpnII", MaterialKind.CATALYST)
    digest = WORKFLOW.digest()
    digested = g.product("digested", "DpnII-cut chromatin", MaterialKind.MOLECULAR,
                         state=cut_contact_ends(digest), chemical_state=digest)
    g.react("digest", "Digest single-nucleus chromatin with DpnII",
            StepKind.DIGESTION,
            ((single, InputRole.TEMPLATE), (dpnii, InputRole.CATALYST)), (digested,))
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
    decrosslinking = g.input("decrosslinking", "Study modification: 65°C for 14–16 h for decrosslinking; placement within the cited workflow unresolved", MaterialKind.CONDITION)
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
    core_source = 'Flyamer et al. published Supplementary Methods, Single-nucleus Hi-C on mouse oocytes and zygotes'
    core_submission = g.product("vbcf_submission", "Purified sonicated DNA submitted to the VBCF NGS Unit",
                                 MaterialKind.MOLECULAR,state=cleaned.state)
    rest = g.product("vbcf_submission_remainder", "Any sonicated stock retained outside the submission",
                     MaterialKind.MOLECULAR,state=cleaned.state)
    g.react("submit_library_input","Allocate the cleaned DNA for VBCF library preparation",StepKind.SPLIT,
            ((cleaned,InputRole.TEMPLATE),),(core_submission,rest),changes_molecule=False,source=core_source)
    g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,"Amount or existence of a retained stock is unassigned."))
    facility = g.input("vbcf_ngs_unit", "VBCF NGS Unit", MaterialKind.CONDITION,
                       source=core_source)
    received = g.product("vbcf_received_dna", "Purified sonicated DNA received at the sequencing facility",
                         MaterialKind.MOLECULAR, state=core_submission.state)
    g.react("transfer_to_vbcf", "Transfer purified sonicated DNA to the VBCF NGS Unit",
            StepKind.GENERIC, ((core_submission, InputRole.TEMPLATE),
                               (facility, InputRole.CONDITION)), (received,),
            changes_molecule=False, source=core_source)
    final = final_library()
    library = g.product("library", "VBCF library retained by the reported size selection",
                        MaterialKind.LIBRARY, state=final, inferred=True, source=LIBRARY_CAVEAT)
    window = g.input("library_size_window", "Reported VBCF 300–1300 bp library selection interval",
                     MaterialKind.SELECTION, source=core_source)
    outside_window = g.product("vbcf_outside_size_window", "Material excluded from the reported size selection",
                               MaterialKind.MOLECULAR, source=core_source)
    service_source = "Flyamer et al. author-submitted GSM2110049 extraction protocol, GSE80006"
    service_stock = g.input("vbcf_neb_reagents", "NEB reagents for VBCF standard Solexa DNA preparation",
                            MaterialKind.MOLECULAR, source=service_source)
    service_library = g.product("vbcf_library_material", "Library material within the VBCF workup",
                                MaterialKind.MOLECULAR, state=final, inferred=True)
    g.react("library_prep", "Account for the unresolved molecular preparation within VBCF",
            StepKind.MAGIC, ((received, InputRole.TEMPLATE),
                             (service_stock, InputRole.STRUCTURAL)), (service_library,),
            source=core_source + "; " + service_source,
            reason="The pronucleus record identifies the NEB reagent family. This boundary does "
                   "not assign the native kit, adapter orders or the chronology of size selection "
                   "relative to end conversion.")
    g.react("vbcf_size_select", "Account for the reported VBCF library size selection",
            StepKind.SELECTION, ((service_library, InputRole.TEMPLATE), (window, InputRole.SELECTION)),
            (library, outside_window), changes_molecule=False, source=core_source)
    g.mark_terminal(Terminal(
        outside_window.id, Disposition.UNRESOLVED,
        "Excluded from the submitted sequencing library. The source leaves its final handling unassigned.",
    ))
    g.declare_reviewed_scope(("submit_library_input", facility.id, "transfer_to_vbcf", received.id,
                              window.id, "vbcf_size_select", "read_nanodrop"),core_source)
    g.declare_reviewed_scope((service_stock.id,), service_source)
    peers = g.input("peer_cell_libraries", "Prepared libraries from other nuclei on the lane",
                    MaterialKind.MOLECULAR, source=CITATION)
    lane_pool = g.product("lane_pool", "Multiplexed HiSeq lane pool (10–24 nuclei)",
                          MaterialKind.LIBRARY, state=final, inferred=True)
    g.react("pool_for_lane", "Pool independent single-nucleus libraries for the HiSeq lane",
            StepKind.POOL, ((library, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)),
            (lane_pool,), source=CITATION)
    g.sequence(lane_pool, SequencingPlan(acquired_roles=("Read 1", "Read 2"),
                                       read_lengths=READ_LENGTHS, limitation=SEQUENCING_UNAVAILABLE,
                                       deposited_reads=(PRONUCLEUS_DEPOSIT,)))
    g.declare_reviewed_scope((
        "nuclei", "isolation", "isolate", "dpnii", "digest", "pbs_wash_condition", "wash_in_pbs",
        "ligation_buffer_wash_condition", "wash_in_ligation_buffer", "contact_ligase", "contact_ligation",
        "phi29", "mda_hexamers", "mda_incubation", "decrosslinking", "mda", "ampure", "mda_cleanup",
        "measure", "sonication_allocation", "select_sonication_input", "sonication_buffer", "dilute_for_sonication", "sonication",
        "sonicate", "cleanup", "fragment_cleanup", "library_prep", "library",
        "peer_cell_libraries", "pool_for_lane", "lane_pool",
    ), CITATION)
    return g.require_publishable()
