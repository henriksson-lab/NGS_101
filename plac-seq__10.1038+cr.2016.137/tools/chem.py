"""Source-owned protocol definition and reaction graph."""
from __future__ import annotations

from dataclasses import replace
from types import SimpleNamespace
from adapter_ligation import reported_adapter_end
from chemdraw import Construct, Scene, Segment, complement_segments, revcomp
from endprep import blunt_duplex_scene, dA_tailed_scene, repair_and_dA_tail
from restriction import Digest, MBOI
from pcr import PCRGeometry
from protocol_model import Drawing, molecule, role
from protocol_graph import SequencingPlan
from protocol_graph import Disposition
from protocol_graph import InputRole
from protocol_graph import Terminal
from protocol_graph import MaterialKind
from protocol_graph import ProtocolGraph
from protocol_graph import StepKind

DEFINITION = SimpleNamespace(
    title='PLAC-seq — proximity ligation-assisted ChIP-seq',
    doi='10.1038/cr.2016.137',
    source_label='Fang et al., Cell Research (2016)',
    summary='In-nucleus restriction digestion and proximity ligation precede shearing and chromatin immunoprecipitation, enriching contacts anchored at a chosen protein or mark.',
    sequencing='Paired-end Illumina reads identify both genomic sides of a protein-anchored proximity-ligation product. Data S1 maps each end separately with BWA-MEM, keeps uniquely mapped cis pairs within 500 bp of an MboI site and removes PCR duplicates; it does not state read lengths.',
    caveat='The MboI fill-in and contact junction are derived from the specified digest and nucleotide mix. Data S1 delegates library construction to Rao et al. 2014, with 20 µL T1 beads and a qPCR-chosen minimal PCR cycle number. The cited procedure names an indexed Illumina adapter and points to an Illumina PCR guide. The compatible 3′ dT shown at ligation is inferred. Study-specific adapter and primer identities, index layout and read lengths remain open.',
)


# Data S1 specifies MboI and biotin-14-dATP during fill-in.
DIGEST = Digest(MBOI, "X" * 16, "X" * 16)
FILLED = DIGEST.fill_in(biotin_base="A")
JUNCTION_TOP_BIOTIN = FILLED.junction_biotin_top[0]
JUNCTION_BOTTOM_BIOTIN = FILLED.junction_biotin_bottom[0]
BOUNDARY = MBOI.bottom_cut
CONTACT = Construct([
    Segment("locus A", "XXX...XXX", placeholder=True),
    Segment("left fill prefix", FILLED.junction[:JUNCTION_TOP_BIOTIN]),
    Segment("top biotin-dA", FILLED.junction[JUNCTION_TOP_BIOTIN:JUNCTION_TOP_BIOTIN + 1], "w1"),
    Segment("left fill suffix", FILLED.junction[JUNCTION_TOP_BIOTIN + 1:BOUNDARY]),
    Segment("right fill prefix", FILLED.junction[BOUNDARY:JUNCTION_BOTTOM_BIOTIN]),
    Segment("opposite bottom biotin-dA", FILLED.junction[JUNCTION_BOTTOM_BIOTIN:JUNCTION_BOTTOM_BIOTIN + 1], "w1"),
    Segment("right fill suffix", FILLED.junction[JUNCTION_BOTTOM_BIOTIN + 1:]),
    Segment("locus B", "XXX...XXX", placeholder=True),
], name="representative biotinylated MboI contact")
FINAL_LIBRARY = Construct([
    role("left library adapter; exact sequence and index assignment unresolved"),
    *(replace(part, name="copied junction " + part.name.split(" biotin")[0], tag=None)
      if "biotin" in part.name else part for part in CONTACT),
    role("right library adapter; exact sequence and index assignment unresolved"),
], name="PLAC-seq contact library (role-level endpoint)")
SPEC = SimpleNamespace(
    TITLE=DEFINITION.title, NOTES="01_plac_seq.html",
    SOURCE=('<a href="https://doi.org/10.1038/cr.2016.137">Fang et al. 2016</a>, Data S1. '
            '<a href="https://doi.org/10.1016/j.cell.2014.11.021">Rao et al. 2014</a>, '
            'Extended Experimental Procedures I.a.1 steps 37–70.'),
    SUMMARY=DEFINITION.summary, CAVEAT=DEFINITION.caveat,
    FINAL_LIBRARY=FINAL_LIBRARY, SEQ_PRIMERS=(),
    FINAL_CAPTION=DEFINITION.sequencing, SEQUENCING_INTRO=DEFINITION.sequencing,
    SEQUENCING_ENDING=DEFINITION.sequencing,
    SEQUENCING_UNAVAILABLE="Data S1 reports paired-end acquisition. The two mates are aligned independently and then rejoined during analysis. Primer identities, index assignment and acquired cycle counts remain unassigned pending the applicable Illumina guide and run metadata.",
    READ_LENGTHS=None, oligos=lambda: (),
)


def digested_ends_scene():
    """Two MboI-cut ends before the recessed 3′ strands are filled."""
    scene = Scene()
    left, right = CONTACT.segments[0], CONTACT.segments[-1]
    overhang = MBOI.overhang
    left_overhang = Segment("locus A 5′ overhang", revcomp(overhang))
    right_overhang = Segment("locus B 5′ overhang", overhang)
    scene.strand("locus A", [left], label="separate cut locus A end")
    scene.anneal("locus A bottom", [left_overhang, *complement_segments([left])],
                 to="locus A", pair=(left.name + "'", left.name), unpaired=(left_overhang.name,),
                 label="separate cut locus A end")
    scene.strand("locus B", [right_overhang, right], label="separate cut locus B end")
    scene.anneal("locus B bottom", complement_segments([right]), to="locus B",
                 pair=(right.name + "'", right.name), label="separate cut locus B end")
    scene.mark("locus A bottom", left_overhang.name, "unpaired 5′ end")
    scene.mark("locus B", right_overhang.name, "unpaired 5′ end")
    return scene


def filled_ends_scene():
    """Separate restriction-fragment ends before proximity ligation."""
    scene = Scene()
    left = CONTACT.segments[:4]
    right = CONTACT.segments[4:]
    for name, segments in (("locus A", left), ("locus B", right)):
        bottom = complement_segments(segments)
        scene.strand(name, segments, label=f"separate filled {name} end")
        scene.anneal(name + " bottom", bottom, to=name,
                     pair=(segments[0].name + "'", segments[0].name),
                     label=f"separate filled {name} end")
    scene.mark("locus A", "top biotin-dA", "new biotin-dA")
    scene.mark("locus B bottom", "opposite bottom biotin-dA'", "new biotin-dA")
    return scene


def contact_scene(*, repaired=False, adapted=False):
    if repaired:
        scene = blunt_duplex_scene(CONTACT, label=CONTACT.name,
                                   five_prime_phosphates=(True, True))
    elif adapted:
        left = role("Unresolved adapter arm", inferred=True)
        donor_end = Segment("Conditional donor dT", "T", inferred=True)
        insert_end = Segment("Insert-derived dA", "A", inferred=True)
        right = role("Opposite unresolved adapter arm", inferred=True)
        scene = Scene.duplex([left, donor_end, *CONTACT, insert_end, right],
                            unpaired=(left.name + "'", right.name + "'"),
                            label="INFERRED — adapter-bearing contact duplex")
        scene.note("top", "Candidate dA/dT interface. Exact stock strands and sealed bonds remain unresolved.")
    else:
        scene = Scene.duplex(list(CONTACT), label=CONTACT.name)
    scene.junction("top", "left fill suffix", "right fill prefix", "proximity ligation")
    scene.mark("top", "top biotin-dA", "biotin-dA")
    scene.mark("bottom", "opposite bottom biotin-dA'", "biotin-dA")
    return scene


def _local_graph(d, final, primers):
    source = f"{d.source_label}; doi:{d.doi}"
    data_s1 = f"{source}; Supplementary information Data S1 (Methods & Materials)"
    graph = ProtocolGraph(d.title, authority=data_s1)
    nuclei = graph.input("nuclei", "0.5–5 M 1% formaldehyde-fixed cells, lysed and SDS-permeabilized (62 °C), Triton-quenched",
                         MaterialKind.BIOLOGICAL,
                         state=molecule("crosslinked nuclei", (role("chromatin contacts"),)), primary=True)
    restriction = graph.input("restriction_enzyme", "MboI, 100 U in NEBuffer 2 (37 °C, 2 h; inactivated 62 °C, 20 min)",
                              MaterialKind.CATALYST)
    digested = graph.product("digested", "restriction-digested chromatin contacts",
                             MaterialKind.MOLECULAR, state=digested_ends_scene())
    graph.react("digest", "MboI-digest chromatin in nuclei, then heat-inactivate MboI", StepKind.DIGESTION,
                ((nuclei, InputRole.TEMPLATE), (restriction, InputRole.CATALYST)), (digested,))
    fill_nucleotides = graph.input("biotin_nucleotides", "15 nmol each dCTP, dGTP, dTTP and biotin-14-dATP",
                                   MaterialKind.MOLECULAR)
    polymerase = graph.input("fill_polymerase", "Klenow fragment, 40 U (37 °C, 1.5 h)",
                             MaterialKind.CATALYST)
    filled = graph.product("filled", "biotin-filled restriction fragment ends",
                           MaterialKind.MOLECULAR,
                           state=filled_ends_scene())
    graph.react("fill", "Fill restriction ends with biotinylated nucleotides",
                StepKind.EXTENSION,
                ((digested, InputRole.TEMPLATE), (fill_nucleotides, InputRole.NUCLEOTIDES),
                 (polymerase, InputRole.CATALYST)), (filled,))
    ligase = graph.input("proximity_ligase", "T4 DNA ligase, 4000 U in 1.2 mL with 1% Triton X-100 and BSA (RT)", MaterialKind.CATALYST)
    contacts = graph.product("contacts", "biotinylated proximity-ligation products",
                             MaterialKind.MOLECULAR,
                             state=contact_scene())
    graph.react("proximity_ligation", "Proximity-ligate inside intact nuclei",
                StepKind.PROXIMITY_LIGATION,
                ((filled, InputRole.TEMPLATE), (ligase, InputRole.CATALYST)), (contacts,))
    shear = graph.input("shear_condition", "RIPA lysis on ice, Covaris M220 sonication (75 W, 10% duty, 200 cycles/burst, 10 min, 7 °C)",
                        MaterialKind.CONDITION)
    sheared = graph.product("sheared", "soluble sheared contact chromatin", MaterialKind.MOLECULAR,
                            state=contacts.state)
    insoluble = graph.product("insoluble_chromatin", "pellet after 14,000 rpm clearing", MaterialKind.WASTE)
    graph.react("shear", "Pellet nuclei, lyse in RIPA, sonicate and clear the lysate", StepKind.FRAGMENTATION,
                ((contacts, InputRole.TEMPLATE), (shear, InputRole.CONDITION)), (sheared, insoluble))
    graph.discard(insoluble, "is pelleted; the cleared supernatant is collected")
    preclear_beads = graph.input("preclear_beads", "Protein G Sepharose for lysate pre-clearing",
                                MaterialKind.SELECTION)
    precleared = graph.product("precleared", "Recovered pre-cleared lysate",
                               MaterialKind.MOLECULAR, state=sheared.state)
    preclear_waste = graph.product("preclear_waste", "Removed pre-clearing beads and associated material",
                                   MaterialKind.WASTE)
    graph.react("preclear", "Pre-clear the lysate on Protein G Sepharose and retain the supernatant",
                StepKind.CLEANUP, ((sheared, InputRole.TEMPLATE),(preclear_beads, InputRole.SELECTION)),
                (precleared, preclear_waste), changes_molecule=False)
    graph.discard(preclear_waste, "Removed while collecting the pre-cleared supernatant.")
    input_control = graph.product("input_control", "~5% pre-cleared lysate saved as input control",
                                  MaterialKind.MOLECULAR, state=precleared.state)
    chip_input = graph.product("chip_input", "Remaining pre-cleared lysate for immunoprecipitation",
                               MaterialKind.MOLECULAR, state=precleared.state)
    graph.react("allocate_chip_input", "Save the input control before antibody addition",
                StepKind.SPLIT, ((precleared, InputRole.TEMPLATE),),
                (input_control, chip_input), changes_molecule=False)
    graph.mark_terminal(Terminal(input_control.id, Disposition.STORED,
                                 "Data S1 saves it as an input control without describing its library processing."))
    antibody = graph.input("antibody", "Selected H3K27ac antibody (ab4729); alternative source targets H3K4me3 or Pol II",
                           MaterialKind.MOLECULAR)
    immune_complex = graph.product("immune_complex", "Antibody-bound chromatin in the lysate",
                                   MaterialKind.MOLECULAR, state=chip_input.state)
    graph.react("bind_chip_antibody", "Bind antibody to the remaining lysate overnight",
                StepKind.BINDING, ((chip_input, InputRole.TEMPLATE), (antibody, InputRole.STRUCTURAL)),
                (immune_complex,))
    capture_beads = graph.input("chip_capture_beads", "BSA-blocked Protein G Sepharose for immunoprecipitation",
                                MaterialKind.SELECTION)
    chip = graph.product("chip", "Washed bead-bound protein-anchored contact chromatin",
                         MaterialKind.MOLECULAR, state=sheared.state)
    chip_waste = graph.product("chip_waste", "Unbound lysate and RIPA, LiCl and TE washes", MaterialKind.WASTE)
    graph.react("chip_capture", "Capture the antibody complexes on Protein G, then wash the beads",
                StepKind.AFFINITY_CAPTURE,
                ((immune_complex, InputRole.TEMPLATE), (capture_beads, InputRole.SELECTION)),
                (chip, chip_waste))
    graph.discard(chip_waste, "Removed during recovery and washing of the immunoprecipitated fraction.")
    reversal = graph.input("reverse_crosslinking", "RNase A (10 µg, 37 °C 1 h) then proteinase K (20 µg, 65 °C overnight or ≥2 h)",
                           MaterialKind.CATALYST)
    purified = graph.product("purified_chip_dna", "purified ChIP contact DNA",
                             MaterialKind.MOLECULAR, state=sheared.state)
    protein_waste = graph.product("protein_waste", "beads, digested protein, RNA and organic phase", MaterialKind.WASTE)
    graph.react("reverse_crosslink", "Reverse crosslinks, phenol/chloroform/isoamyl alcohol extract and ethanol-precipitate",
                StepKind.DEPROTEINIZATION,
                ((chip, InputRole.TEMPLATE), (reversal, InputRole.CATALYST)),
                (purified, protein_waste))
    graph.discard(protein_waste, "is removed by extraction and precipitation")
    streptavidin = graph.input("streptavidin", "Dynabeads MyOne Streptavidin T1, 20 µL per sample",
                               MaterialKind.SELECTION)
    enriched = graph.product("enriched", "biotin-junction-enriched PLAC-seq contacts",
                             MaterialKind.MOLECULAR, state=chip.state)
    nonjunction = graph.product("nonjunction", "non-biotinylated ChIP DNA", MaterialKind.WASTE)
    graph.react("junction_capture", "Enrich biotinylated contact junctions (in situ Hi-C pull-down, 20 µL T1 beads)",
                StepKind.AFFINITY_CAPTURE,
                ((purified, InputRole.TEMPLATE), (streptavidin, InputRole.SELECTION)),
                (enriched, nonjunction))
    graph.discard(nonjunction, "does not retain a biotinylated proximity-ligation junction")
    # Fang Data S1 delegates this branch to Rao 2014, Extended Experimental
    # Procedures I.a.1 steps 43–60, with its own bead volume and PCR cycle rule.
    endprep_source = ("Fang et al. Data S1, Biotin pull-down and library construction; "
                      "Rao et al. Extended Experimental Procedures I.a.1 steps 39–53")
    def recover_beads(key, substrate, label):
        buffers = graph.input(key + "_buffers", label, MaterialKind.CONDITION, source=endprep_source)
        recovered = graph.product(key + "_retained", label + " — retained contact-bearing beads",
                                  MaterialKind.MOLECULAR, state=substrate.state)
        removed = graph.product(key + "_removed", "Separated bead-workup solutions", MaterialKind.WASTE)
        graph.react(key, label, StepKind.CLEANUP,
                    ((substrate, InputRole.TEMPLATE), (buffers, InputRole.CONDITION)),
                    (recovered, removed), changes_molecule=False, source=endprep_source)
        graph.discard(removed, "Separated from the retained bead-bound contact library.")
        graph.declare_reviewed_scope((buffers.id, key), endprep_source)
        return recovered

    enriched = recover_beads("capture_workup", enriched, "Wash captured DNA beads into end-repair buffer")
    end_repair = graph.input("end_repair_enzymes", "T4 PNK, T4 DNA polymerase and Klenow",
                             MaterialKind.CATALYST)
    repaired = graph.product("end_repaired", "blunt, 5′-phosphorylated contact DNA on T1 beads",
                             MaterialKind.MOLECULAR, state=contact_scene(repaired=True))
    graph.react("end_repair", "Repair the sheared ends on beads", StepKind.END_REPAIR,
                ((enriched, InputRole.TEMPLATE), (end_repair, InputRole.CATALYST)), (repaired,))
    repaired = recover_beads("end_repair_workup", repaired, "Recover the blunt DNA beads into dA-tailing buffer")
    tail_polymerase = graph.input("tail_polymerase", "Klenow exo-minus", MaterialKind.CATALYST)
    datp = graph.input("datp", "dATP", MaterialKind.OLIGO)
    tailed_scene = dA_tailed_scene(repair_and_dA_tail(CONTACT), label=CONTACT.name)
    tailed_scene.junction("top", "left fill suffix", "right fill prefix", "proximity ligation")
    tailed_scene.mark("top", "top biotin-dA", "biotin-dA")
    tailed_scene.mark("bottom", "opposite bottom biotin-dA'", "biotin-dA")
    tailed = graph.product("a_tailed", "contact DNA bearing opposed 3′ dA overhangs",
                           MaterialKind.MOLECULAR, state=tailed_scene)
    graph.react("a_tail", "Add 3′ dA to repaired contact DNA", StepKind.TAILING,
                ((repaired, InputRole.TEMPLATE), (datp, InputRole.STRUCTURAL),
                 (tail_polymerase, InputRole.CATALYST)), (tailed,))
    tailed = recover_beads("tailing_workup", tailed, "Recover the dA-tailed beads into Quick Ligation buffer")
    adapter_geometry = reported_adapter_end(
        "Illumina indexed adapter", kind="cohesive", polarity="3-prime", terminal_sequence="T",
        substrate_scenes=(tailed.state,), inferred=True,
        statement="INFERRED — the delegated Rao protocol specifies dA-tailing before indexed "
                  "adapter ligation. The complementary 3′ dT is conditional. The exact stock "
                  "and sealed junction remain unresolved.")
    adapter_view = adapter_geometry.scenes[0]
    adapter = graph.input("indexed_adapter", "Illumina indexed adapter, exact stock unresolved",
                          MaterialKind.ADAPTER, state=adapter_view, inferred=True)
    quick_ligase = graph.input("quick_ligase", "NEB DNA Quick Ligase", MaterialKind.CATALYST)
    adapted = graph.product("adapter_ready", "bead-bound PLAC-seq contacts with unresolved Illumina adapter ends",
                            MaterialKind.MOLECULAR, state=contact_scene(adapted=True))
    graph.react("adapter_ligation", "INFERRED end interface — ligate the indexed Illumina adapter", StepKind.LIGATION,
                ((tailed, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (quick_ligase, InputRole.CATALYST)), (adapted,),
                geometry=adapter_geometry)
    wash_buffer = graph.input(
        "post_ligation_buffers", "TWB washes and final Tris resuspension",
        MaterialKind.CONDITION,
    )
    washed_contacts = graph.product(
        "washed_contacts", "Washed T1 beads bearing adapter-ligated contacts",
        MaterialKind.MOLECULAR, state=adapted.state,
    )
    post_ligation_liquid = graph.product(
        "post_ligation_liquid", "Separated ligation supernatant and bead washes",
        MaterialKind.WASTE,
    )
    graph.react("post_ligation_wash", "Recover T1 beads, wash and resuspend in Tris",
                StepKind.CLEANUP,
                ((adapted, InputRole.TEMPLATE), (wash_buffer, InputRole.CONDITION)),
                (washed_contacts, post_ligation_liquid),
                source="Fang Data S1, lines 57–61; Rao 2014 Extended Experimental "
                       "Procedures I.a.1 steps 55–60, standard direct-on-bead route.")
    graph.discard(post_ligation_liquid, "Rao steps 55–58 discard these liquids after magnetic separation.")
    reviewed = ["nuclei", "restriction_enzyme", "digest", "biotin_nucleotides",
                "fill_polymerase", "fill", "proximity_ligase", "proximity_ligation",
                "shear_condition", "shear", "preclear_beads", "preclear", "allocate_chip_input",
                "antibody", "bind_chip_antibody", "chip_capture_beads", "chip_capture",
                "reverse_crosslinking", "reverse_crosslink", "streptavidin",
                "junction_capture", "end_repair_enzymes", "end_repair", "tail_polymerase",
                "datp", "a_tail", "indexed_adapter", "quick_ligase", "adapter_ligation",
                "post_ligation_buffers", "post_ligation_wash"]
    qpcr_source = "Fang Data S1, Biotin pull-down and library construction, lines 57–61"
    minimum = graph.input("minimum_enrichment_cycles", "Minimal amplification cycles determined by qPCR",
                          MaterialKind.CONDITION, source=qpcr_source)
    graph.declare_reviewed_scope((minimum.id,), qpcr_source)
    forward = graph.input("library_forward", "delegated in situ Hi-C forward PCR primer (identity unresolved)", MaterialKind.OLIGO)
    reverse = graph.input("library_reverse", "delegated in situ Hi-C reverse PCR primer (identity unresolved)", MaterialKind.OLIGO)
    polymerase = graph.input("library_polymerase", "library PCR polymerase (identity unresolved in inspected Data S1)", MaterialKind.CATALYST)
    original_contact = washed_contacts.state.strands["top"].segs
    left, *_, right = final
    contact_names = {part.name for part in CONTACT}
    copied_parts = [
        replace(part, name="copied junction " + part.name.split(" biotin")[0], tag=None)
        if "biotin" in part.name else part
        for part in original_contact if part.name in contact_names
    ]
    copied_contact = Scene.duplex(
        [left, *copied_parts, right], on="left fill prefix",
        unpaired=(left.name + "'", right.name + "'"),
        label="INFERRED — soluble copies of the junction without the original biotin labels",
    )
    copied_contact.junction("top", "left fill suffix", "right fill prefix",
                            "Copied proximity-ligation junction")
    mixture = Drawing(tuple((*washed_contacts.state.rows(), *copied_contact.rows())))
    amplified = graph.product("library_amplified", "PCR mixture with amplified contacts and T1 beads",
                              MaterialKind.MOLECULAR, state=mixture)
    graph.react("library_pcr", "Amplify PLAC-seq contacts with a qPCR-chosen minimal cycle number", StepKind.PCR,
                ((washed_contacts, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                 (minimum, InputRole.CONDITION)),
                (amplified,), geometry=PCRGeometry.unavailable(
                    washed_contacts.state, reason="Data S1 lines 57–61 delegates library construction to Rao 2014 and specifies qPCR cycle selection; exact primer sites on this pre-PCR substrate remain unresolved in Rao step 60, which refers to Illumina 2007 (1003492 Rev. A). The available 11251892 Rev. A is a distinct guide."))
    cleanup_source = "Fang Data S1 lines 57–61; delegated Rao I.a.1 steps 61–70."
    dilute_condition = graph.input("post_pcr_dilution_condition", "Adjust total library volume to 250 µL",
                                   MaterialKind.CONDITION, source=cleanup_source)
    diluted = graph.product("diluted_pcr_library", "Diluted PCR mixture with T1 beads",
                            MaterialKind.MOLECULAR, state=amplified.state)
    graph.react("dilute_pcr_library", "Adjust the PCR mixture volume before separating the T1 beads",
                StepKind.GENERIC, ((amplified, InputRole.TEMPLATE), (dilute_condition, InputRole.CONDITION)),
                (diluted,), changes_molecule=False, source=cleanup_source)
    supernatant = graph.product("amplicon_solution", "Amplified contacts transferred from the T1 beads",
                                MaterialKind.MOLECULAR, state=copied_contact)
    spent_t1 = graph.product("spent_t1", "T1 beads separated after amplification", MaterialKind.WASTE)
    graph.react("remove_t1", "Separate T1 beads and collect the PCR solution", StepKind.CLEANUP,
                ((diluted, InputRole.TEMPLATE),), (supernatant, spent_t1),
                changes_molecule=False, source=cleanup_source)
    graph.discard(spent_t1, "The delegated procedure discards the T1 beads after transferring the solution.")
    spri = graph.input("library_spri_supplies", "AMPure XP beads for library PCR cleanup",
                       MaterialKind.SELECTION, source=cleanup_source)
    bound = graph.product("spri_retained_library", "Amplified contacts retained on AMPure XP beads",
                          MaterialKind.MOLECULAR, state=supernatant.state)
    removed = graph.product("library_spri_reject", "Separated AMPure-binding supernatant", MaterialKind.WASTE)
    graph.react("bind_library_spri", "Capture PCR products and remove the clear solution",
                StepKind.CLEANUP, ((supernatant,InputRole.TEMPLATE),(spri,InputRole.SELECTION)),
                (bound,removed), changes_molecule=False, source=cleanup_source)
    graph.discard(removed, "Separated from the retained PCR products.")
    second_spri = graph.input("second_library_spri", "First ethanol wash, Tris resuspension and fresh AMPure XP",
                              MaterialKind.CONDITION, source=cleanup_source)
    rebound = graph.product("spri_rebound_library", "PCR library retained after the second AMPure treatment",
                            MaterialKind.MOLECULAR, state=bound.state)
    short_fraction = graph.product("second_spri_waste", "First wash and second removed supernatant",
                                   MaterialKind.WASTE)
    graph.react("rebind_library_spri", "Wash, resuspend and recover the bead fraction again",
                StepKind.CLEANUP, ((bound,InputRole.TEMPLATE),(second_spri,InputRole.CONDITION)),
                (rebound,short_fraction), changes_molecule=False, source=cleanup_source)
    graph.discard(short_fraction, "The delegated second treatment removes traces of short products.")
    wash = graph.input("library_spri_workup", "Two final ethanol washes and Tris elution",
                       MaterialKind.CONDITION, source=cleanup_source)
    library = graph.product("library_library", "Eluted PLAC-seq contact sequencing library",
                            MaterialKind.LIBRARY, state=rebound.state)
    spent = graph.product("library_spri_waste", "Removed washes and spent AMPure beads", MaterialKind.WASTE)
    graph.react("purify_library", "Wash the AMPure-bound PCR library and transfer the Tris eluate",
                StepKind.CLEANUP, ((rebound, InputRole.TEMPLATE), (wash, InputRole.CONDITION)),
                (library, spent), source=cleanup_source, changes_molecule=False)
    graph.discard(spent, "Separated from the final library.")
    graph.sequence(library, SequencingPlan(library=final, acquired_roles=("Read 1", "Read 2"),
        read_uses={"Read 1": "include", "Read 2": "include"}, limitation=SPEC.SEQUENCING_UNAVAILABLE))
    reviewed.extend(("library_forward", "library_reverse", "library_polymerase", "library_pcr"))
    graph.declare_reviewed_scope((dilute_condition.id, "dilute_pcr_library", "remove_t1", "library_spri_supplies", "bind_library_spri", second_spri.id, "rebind_library_spri", wash.id, "purify_library", "library_library"), cleanup_source)
    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()


def protocol_graph():
    return _local_graph(DEFINITION, SPEC.FINAL_LIBRARY, SPEC.SEQ_PRIMERS)

SPEC.protocol_graph = protocol_graph
