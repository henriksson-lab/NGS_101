"""Molecular model for the MboI implementation of Rao et al. in situ Hi-C."""
from __future__ import annotations
from dataclasses import replace
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Construct, Scene, Segment, complement_segments
from restriction import Digest, MBOI
from adapter_ligation import reported_adapter_end
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene
from pcr import PCRGeometry
from protocol_graph import (InputRole, MaterialKind, MolecularRelation, ProtocolGraph,
                            SequencingPlan, StepKind)
from protocol_model import molecule, role
from single_cell_hic import ContactWorkflow, unresolved_illumina_library


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    return Segment(name=name, top=top, tag=tag, **kw)


DEMO = Digest(MBOI, "X" * 18, "X" * 18)
FILLED = DEMO.fill_in(biotin_base="A")
SHEAR_RANGE_BP = (300, 500)
WORKFLOW = ContactWorkflow("in situ Hi-C", MBOI, "bulk nuclei", "biotin-fill",
                           "PCR", capture=True)
TITLE = "in situ Hi-C — MboI proximity ligation in intact nuclei"
CITATION = 'Defining source: <a href="https://doi.org/10.1016/j.cell.2014.11.021">Rao et al., <i>Cell</i> (2014)</a>.'
LIBRARY_CAVEAT = "Rao et al. specify ligation of an indexed Illumina adapter to an on-bead dA-tailed insert. The bead-bound junction retains the biotin label, and the amplified copies retain the junction sequence. The compatible 3′ dT donor end is inferred; the exact indexed oligos and kit generation remain unresolved."
SEQUENCING_UNAVAILABLE = "The source does not print or identify the sequencing-primer set."
PCR_SOURCE = ("Rao et al. Extended Experimental Procedures, T1-bead library PCR; "
              "cited Illumina Genomic DNA Sample Prep Oligo Only Kit guide "
              "(2007), part 1003492 Rev. A")
PCR_CONTACT_LIMIT = (
    "PCR receives washed T1-bead-associated ligated DNA. Rao et al. cite Illumina guide "
    "1003492 Rev. A for PCR and separately describe the indexed adapter in the ligation. "
    "The vendor's surviving Genomic DNA Sample Prep Oligo Only contents list Primer 1.1 "
    "and 2.1, with no demonstrated identity to the ordered primers and indexed adapter "
    "used in this particular preparation. The retained dA/dT seal leaves occupied primer "
    "contacts open."
)

REQUIRED_ROLES = ("Read 1", "Read 2")


def cleavage_scene() -> Scene:
    top = [seg("left locus", DEMO.left_flank, placeholder=True),
           seg("MboI site", MBOI.site, "me"),
           seg("right locus", DEMO.right_flank, placeholder=True)]
    sc = Scene.duplex(top, label="chromatin DNA")
    sc.junction("top", "left locus", "MboI site", "top cut")
    sc.junction("bottom", "MboI site'", "right locus'", "bottom cut")
    sc.labels("top")
    return sc


def cut_left_scene() -> Scene:
    left = seg("left locus", DEMO.left_flank, placeholder=True)
    over = seg("5-prime GATC overhang", MBOI.overhang, "me")
    sc = Scene(); sc.strand("top", [left], label="left fragment")
    sc.anneal("bottom", [over, *complement_segments([left])], to="top",
              pair=("left locus'", "left locus"), label="left fragment")
    sc.mark("bottom", "5-prime GATC overhang", "cohesive end")
    return sc


def cut_right_scene() -> Scene:
    over = seg("5-prime GATC overhang", MBOI.overhang, "me")
    right = seg("right locus", DEMO.right_flank, placeholder=True)
    sc = Scene(); sc.strand("top", [over, right], label="right fragment")
    sc.anneal("bottom", complement_segments([right]), to="top",
              pair=("right locus'", "right locus"), label="right fragment")
    sc.mark("top", "5-prime GATC overhang", "cohesive end")
    return sc


def filled_left_scene() -> Scene:
    made = FILLED.left_new_top
    bio = FILLED.biotin_left_top[0]
    top = [seg("left locus", DEMO.left_flank, placeholder=True),
           seg("new fill before biotin", made[:bio], "me"),
           seg("new biotin-dA", made[bio:bio + 1], "w1"),
           seg("new fill after biotin", made[bio + 1:], "me")]
    sc = Scene.duplex(top, label="filled left end")
    sc.mark("top", "new fill before biotin", "Klenow fill-in",
            through="new fill after biotin")
    sc.mark("top", "new biotin-dA", "biotin")
    return sc


def filled_right_scene() -> Scene:
    # The new strand is stored 5'->3'; reverse its coordinates for the bottom
    # strand as drawn left-to-right (3'->5').
    overhang = MBOI.overhang
    drawn_bio = len(overhang) - 1 - FILLED.biotin_right_bottom[0]
    top = [seg("existing before opposite biotin", overhang[:drawn_bio], "me"),
           seg("opposite new biotin-dA", overhang[drawn_bio:drawn_bio + 1], "w1"),
           seg("existing after opposite biotin", overhang[drawn_bio + 1:], "me"),
           seg("right locus", DEMO.right_flank, placeholder=True)]
    sc = Scene.duplex(top, label="filled right end")
    sc.mark("bottom", "opposite new biotin-dA'", "new bottom-strand biotin-dA")
    return sc


def contact_junction() -> Construct:
    """One chimeric molecule after two filled MboI ends ligate."""
    junction = FILLED.junction
    top_bio = FILLED.junction_biotin_top[0]
    bottom_bio = FILLED.junction_biotin_bottom[0]
    boundary = MBOI.bottom_cut
    return Construct([
        seg("locus A", "X" * 22, placeholder=True),
        seg("left filled prefix", junction[:top_bio], "me"),
        seg("top biotin-dA", junction[top_bio:top_bio + 1], "w1"),
        seg("left filled suffix", junction[top_bio + 1:boundary], "me"),
        seg("right filled prefix", junction[boundary:bottom_bio], "me"),
        seg("opposite bottom biotin-dA", junction[bottom_bio:bottom_bio + 1], "w1"),
        seg("right filled suffix", junction[bottom_bio + 1:], "me"),
        seg("locus B", "X" * 22, placeholder=True),
    ], name="MboI proximity-ligation product")


contact_product = contact_junction


def sheared_insert() -> Construct:
    return Construct([
        seg("locus A read end", "XXX...XXX", placeholder=True),
        *list(contact_junction().slice("left filled prefix", "right filled suffix")),
        seg("locus B read end", "XXX...XXX", placeholder=True),
    ], name="biotin-selected Hi-C insert")


def tailed_insert_scene(insert=None) -> Scene:
    if insert is None:
        insert = sheared_insert()
    return dA_tailed_scene(EndPreparedDuplex(
        insert, five_prime_phosphate=True, three_prime_overhang="A"),
        label="Bead-bound contact DNA, dA-tailed")


def indexed_adapter_geometry(substrate: Scene):
    return reported_adapter_end(
        "indexed Illumina adapter", kind="cohesive", polarity="3-prime", terminal_sequence="T",
        substrate_scenes=(substrate,), inferred=True,
        statement="INFERRED — Rao Extended Experimental Procedures I.a.1 steps 48–55 "
                  "and the 2007 Illumina guide Fig. 2 and pp. 11–12 describe dA-tailing "
                  "before adapter ligation. The compatible donor 3′ dT is inferred.",
    )


def ligated_insert_scene(tailed=None) -> Scene:
    if tailed is None:
        tailed = tailed_insert_scene()
    *insert, source_tail = tailed.strands["top"].segs
    left = role("unresolved 5′ adapter arm", inferred=True)
    donor_end = seg("inferred adapter-derived dT", "T", inferred=True)
    tail = replace(source_tail, name="insert-derived dA", inferred=True)
    right = role("unresolved 3′ adapter arm", inferred=True)
    parts = [left, donor_end, *insert, tail, right]
    scene = Scene.duplex(parts, label="Bead-bound ligated contact DNA; local inferred junctions",
                         unpaired=(left.name + "'", right.name + "'"))
    for strand, suffix in (("top", ""), ("bottom", "'")):
        scene.junction(strand, donor_end.name + suffix, "locus A read end" + suffix,
                       "inferred adapter junction")
        scene.junction(strand, tail.name + suffix, right.name + suffix, "inferred adapter junction")
    return scene

def final_library(source_insert=None) -> Construct:
    """Indexed Illumina library; the protocol does not disclose adapter bases."""
    # The bead-bound parents carry biotin-dA. PCR daughters carry the same
    # junction bases, but the parent modifications are not copied.
    if source_insert is None:
        source_insert = sheared_insert()
    insert = Construct([
        replace(part, name="copied junction " + part.name.split(" biotin")[0],
                tag="me")
        if "biotin" in part.name else part
        for part in source_insert
    ], name="copied Hi-C insert")
    return unresolved_illumina_library(insert,
        "in situ Hi-C sequencing library", indexed=True)


def protocol_graph() -> ProtocolGraph:
    """Rao's bulk-nucleus MboI route, including the source-limited library shell."""
    g = ProtocolGraph(TITLE, authority=CITATION)
    sample = g.input("sample", "1% formaldehyde-crosslinked, glycine-quenched cells",
                     MaterialKind.BIOLOGICAL,
                     state=molecule("fixed chromatin", (role("chromosomal DNA"),)),
                     primary=True)
    lysis = g.input("lysis_sds", "Hi-C lysis buffer (0.2% Igepal), then 0.5% SDS at 62 °C quenched with Triton X-100",
                    MaterialKind.CONDITION)
    nuclei = g.product("nuclei", "permeabilized intact nuclei", MaterialKind.BIOLOGICAL,
                       state=molecule("fixed chromatin", (role("chromosomal DNA"),)))
    g.react("lyse_permeabilize", "Lyse cells and permeabilize nuclei", StepKind.PERMEABILIZATION,
            ((sample, InputRole.TEMPLATE), (lysis, InputRole.CONDITION)), (nuclei,))
    mboi = g.input("mboi", "MboI (100 U, NEB R0147), heat-inactivated at 62 °C", MaterialKind.CATALYST)
    cut = g.product("cut", "MboI-cut chromatin", MaterialKind.MOLECULAR,
                    state=cleavage_scene(), chemical_state=DEMO)
    g.react("digest", "Digest chromatin in intact nuclei with MboI", StepKind.DIGESTION,
            ((nuclei, InputRole.TEMPLATE), (mboi, InputRole.CATALYST)), (cut,))

    biotin = g.input("biotin_datp", "biotin-14-dATP with dCTP, dGTP, dTTP", MaterialKind.MOLECULAR)
    klenow = g.input("klenow", "DNA polymerase I Large (Klenow) Fragment", MaterialKind.CATALYST)
    filled = g.product("filled", "biotin-filled MboI ends", MaterialKind.MOLECULAR,
                       state=filled_left_scene(), chemical_state=FILLED)
    g.react("fill", "Fill MboI ends with biotin-dATP", StepKind.EXTENSION,
            ((cut, InputRole.TEMPLATE), (biotin, InputRole.STRUCTURAL),
             (klenow, InputRole.CATALYST)), (filled,),
            relations=(MolecularRelation.RESTRICTION_FILL,))

    ligase = g.input("contact_ligase", "T4 DNA ligase (NEB M0202), 4 h room temperature",
                     MaterialKind.CATALYST)
    contacts = g.product("contacts", "biotin-marked contact junctions",
                         MaterialKind.MOLECULAR, state=contact_junction())
    g.react("contact_ligation", "Ligate filled chromatin ends in intact nuclei",
            StepKind.PROXIMITY_LIGATION,
            ((filled, InputRole.TEMPLATE), (ligase, InputRole.CATALYST)),
            (contacts,), relations=(MolecularRelation.CONTACT_JUNCTION,))

    protease = g.input("proteinase_k", "proteinase K + SDS at 55 °C, then NaCl at 68 °C",
                       MaterialKind.CATALYST)
    reversed_dna = g.product("decrosslinked", "deproteinized, crosslink-reversed contact DNA",
                             MaterialKind.MOLECULAR, state=contact_junction())
    g.react("reverse_crosslinks", "Degrade protein and reverse crosslinks",
            StepKind.DEPROTEINIZATION,
            ((contacts, InputRole.TEMPLATE), (protease, InputRole.CATALYST)), (reversed_dna,))
    ethanol = g.input("ethanol_precipitation", "ethanol/sodium acetate precipitation, 70% ethanol washes",
                      MaterialKind.CONDITION)
    purified = g.product("purified_dna", "purified contact DNA", MaterialKind.MOLECULAR,
                         state=contact_junction())
    g.react("precipitate", "Ethanol-precipitate and redissolve the DNA", StepKind.EXTRACTION,
            ((reversed_dna, InputRole.TEMPLATE), (ethanol, InputRole.CONDITION)), (purified,))
    shear = g.input("shear", "Covaris LE220 shearing to 300–500 bp", MaterialKind.CONDITION)
    sheared = g.product("sheared", "sheared contact DNA",
                        MaterialKind.MOLECULAR, state=sheared_insert())
    g.react("fragment", "Shear contact DNA",
            StepKind.FRAGMENTATION,
            ((purified, InputRole.TEMPLATE), (shear, InputRole.CONDITION)),
            (sheared,))
    # Rao Extended Experimental Procedures, steps 29–35.
    ampure = g.input("size_selection_ampure", "First-cut AMPure XP at 0.55×", MaterialKind.SELECTION)
    first_supernatant = g.product("size_selection_supernatant", "first-cut supernatant enriched for shorter DNA",
                                    MaterialKind.MOLECULAR, state=sheared.state)
    upper_waste = g.product("size_selection_upper_waste", "first-cut beads retaining longer DNA",
                            MaterialKind.WASTE)
    g.react("size_select_upper", "Remove longer DNA and retain the supernatant",
            StepKind.SELECTION, ((sheared, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)),
            (first_supernatant, upper_waste), changes_molecule=False)
    g.discard(upper_waste, "Discard first-cut beads.")
    second_beads = g.product("size_selection_beads", "second-cut beads enriched for 300–500 bp DNA",
                             MaterialKind.MOLECULAR, state=first_supernatant.state)
    lower_waste = g.product("size_selection_lower_waste", "second-cut supernatant containing short DNA and degraded RNA",
                            MaterialKind.WASTE)
    second_cut = g.input("size_selection_second_ampure",
                         "Add 30 µL fresh AMPure XP to the first supernatant",
                         MaterialKind.SELECTION)
    g.react("size_select_lower", "Retain the target DNA on fresh AMPure beads",
            StepKind.SELECTION,
            ((first_supernatant, InputRole.TEMPLATE), (second_cut, InputRole.SELECTION)),
            (second_beads, lower_waste), changes_molecule=False)
    g.discard(lower_waste, "Discard second-cut supernatant.")
    fragments = g.product("fragments", "Tris eluate enriched for 300–500 bp contact fragments",
                          MaterialKind.MOLECULAR, state=second_beads.state)
    wash = g.input("size_selection_wash", "70% ethanol washes and Tris elution", MaterialKind.CONDITION)
    wash_waste = g.product("size_selection_washes", "second-cut ethanol wash fractions", MaterialKind.WASTE)
    g.react("size_select", "Wash the second-cut beads and elute DNA in Tris", StepKind.CLEANUP,
            ((second_beads, InputRole.TEMPLATE), (wash, InputRole.CONDITION)),
            (fragments, wash_waste), changes_molecule=False)
    g.discard(wash_waste, "Remove ethanol washes before Tris elution.")
    beads = g.input("streptavidin", "Dynabeads MyOne Streptavidin T1, 55 °C TWB washes", MaterialKind.SELECTION)
    selected = g.product("selected", "biotin-enriched contact fragments",
                         MaterialKind.MOLECULAR, state=fragments.state)
    unbound = g.product("unbound", "fragments without a captured biotin junction",
                        MaterialKind.WASTE)
    g.react("capture", "Capture biotin-bearing contact fragments",
            StepKind.AFFINITY_CAPTURE,
            ((fragments, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
            (selected, unbound))
    g.discard(unbound, "does not carry a captured biotin-marked contact junction")

    repair_source = "Rao et al. Extended Experimental Procedures, steps 43–44"
    pnk = g.input("end_repair_pnk", "T4 PNK", MaterialKind.CATALYST, source=repair_source)
    pol = g.input("end_repair_polymerase", "T4 DNA polymerase", MaterialKind.CATALYST,
                  source=repair_source)
    klenow = g.input("end_repair_klenow", "Klenow fragment", MaterialKind.CATALYST,
                     source=repair_source)
    nucleotides = g.input("end_repair_dntps", "End-repair dNTP mix", MaterialKind.MOLECULAR,
                          source=repair_source)
    repair_buffer = g.input("end_repair_buffer", "T4 DNA ligase buffer with ATP",
                            MaterialKind.CONDITION, source=repair_source)
    repaired = g.product("repaired", "bead-bound end-repaired fragments; biotin removed from unligated ends",
                         MaterialKind.MOLECULAR, state=blunt_duplex_scene(
                             selected.state, label="Representative blunt repaired insert",
                             five_prime_phosphates=(True, True)))
    g.react("end_repair", "Repair sheared ends and remove biotin from unligated ends on beads",
            StepKind.END_REPAIR,
            ((selected, InputRole.TEMPLATE), (pnk, InputRole.CATALYST),
             (pol, InputRole.CATALYST), (klenow, InputRole.CATALYST),
             (nucleotides, InputRole.STRUCTURAL), (repair_buffer, InputRole.CONDITION)),
            (repaired,), source=repair_source)

    def wash_bound_fragments(key, substrate, buffer, source):
        workup = g.input(key + "_buffer", "TWB washes and exchange into " + buffer,
                         MaterialKind.SELECTION, source=source)
        retained = g.product(key + "_retained", "Bead-bound DNA in " + buffer,
                             MaterialKind.MOLECULAR, state=substrate.state)
        waste = g.product(key + "_waste", "Removed reaction liquid and wash fractions", MaterialKind.WASTE)
        g.react(key, "Wash bound DNA and exchange into " + buffer, StepKind.CLEANUP,
                ((substrate, InputRole.TEMPLATE), (workup, InputRole.SELECTION)),
                (retained, waste), changes_molecule=False, source=source)
        g.discard(waste, "Removed after magnetic recovery.")
        return retained

    repaired_clean = wash_bound_fragments("post_end_repair_wash", repaired, "NEBuffer 2",
                                           "Rao et al. Extended Experimental Procedures, steps 44–47")
    exo_minus = g.input("klenow_exo_minus", "Klenow exo minus (NEB M0212)",
                        MaterialKind.CATALYST)
    datp = g.input("da_tail_datp", "dATP for the attachment mix", MaterialKind.MOLECULAR)
    tail_buffer = g.input("da_tail_buffer", "NEBuffer 2 in the dATP attachment mix",
                          MaterialKind.CONDITION,
                          source="Rao et al. Extended Experimental Procedures, step 48")
    tailed = g.product("tailed", "bead-bound 3′-dA-tailed fragments",
                       MaterialKind.MOLECULAR, state=tailed_insert_scene(Construct(repaired_clean.state.strands["top"].segs)))
    g.react("da_tail", "Add 3′ dA on beads", StepKind.TAILING,
            ((repaired_clean, InputRole.TEMPLATE), (exo_minus, InputRole.CATALYST),
             (datp, InputRole.STRUCTURAL), (tail_buffer, InputRole.CONDITION)), (tailed,),
            source="Rao et al. Extended Experimental Procedures, steps 48–49")
    tailed_clean = wash_bound_fragments("post_da_tail_wash", tailed, "Quick ligation reaction buffer",
                                        "Rao et al. Extended Experimental Procedures, steps 49–53")
    adapter_geometry = indexed_adapter_geometry(tailed_clean.state)
    adapter = g.input("adapter", "source-unspecified indexed Illumina adapter",
                      MaterialKind.ADAPTER, state=adapter_geometry.scenes[0],
                      inferred=True, source=LIBRARY_CAVEAT)
    adapter_ligase = g.input("adapter_ligase", "NEB Quick ligase (M2200), 15 min", MaterialKind.CATALYST)
    ligated = g.product("ligated", "adapter-ligated contact DNA",
                        MaterialKind.MOLECULAR, state=ligated_insert_scene(tailed_clean.state), inferred=True)
    g.react("adapter_ligation", "INFERRED — ligate an Illumina indexed adapter on beads",
            StepKind.LIGATION,
            ((tailed_clean, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
             (adapter_ligase, InputRole.CATALYST)), (ligated,),
            geometry=adapter_geometry)
    ligation_washes = g.input("ligation_washes", "TWB washes and Tris resuspension",
                             MaterialKind.SELECTION)
    washed = g.product("washed_ligated", "washed bead-bound adapter-ligated DNA",
                       MaterialKind.MOLECULAR, state=ligated.state, inferred=True)
    wash_waste = g.product("ligation_wash_waste", "discarded ligation supernatant and washes",
                           MaterialKind.WASTE)
    g.react("post_ligation_washes", "Wash bead-bound fragments after ligation and resuspend in Tris",
            StepKind.CLEANUP,
            ((ligated, InputRole.TEMPLATE), (ligation_washes, InputRole.SELECTION)),
            (washed, wash_waste), changes_molecule=False)
    g.discard(wash_waste, "removed with the ligation supernatant and post-ligation washes")
    forward = g.input("pcr_forward", "Illumina PCR forward primer", MaterialKind.OLIGO,
                      inferred=True, source=PCR_SOURCE)
    reverse = g.input("pcr_reverse", "Illumina PCR reverse primer", MaterialKind.OLIGO,
                      inferred=True, source=PCR_SOURCE)
    polymerase = g.input("pcr_polymerase", "Illumina (2007) PCR protocol polymerase", MaterialKind.CATALYST)
    pcr_program = g.input("library_pcr_program", "Amplify for 4–12 PCR cycles",
                          MaterialKind.CONDITION, source=PCR_SOURCE)
    carried_insert = Construct(washed.state.strands["top"].segs).slice(
        "locus A read end", "locus B read end")
    final = final_library(carried_insert)
    amplified = g.product("amplified", "amplified in situ Hi-C library (before cleanup)",
                          MaterialKind.LIBRARY, state=final, inferred=True,
                          source=LIBRARY_CAVEAT)
    g.react("library_pcr", "PCR-amplify the library off the T1 beads", StepKind.PCR,
            ((washed, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
             (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
             (pcr_program, InputRole.CONDITION)),
            (amplified,), geometry=PCRGeometry.unavailable(
                washed.state, reason=PCR_CONTACT_LIMIT), source=PCR_SOURCE)
    recovery_source = "Rao et al., In Situ Hi-C Protocol, steps 61–62"
    volume = g.input("pcr_final_volume", "Bring the amplified library to 250 µL",
                     MaterialKind.CONDITION, source=recovery_source)
    adjusted = g.product("pcr_adjusted_volume", "Amplified library in suspension with T1 beads",
                         MaterialKind.MOLECULAR, state=amplified.state, inferred=True)
    g.react("adjust_pcr_volume", "Adjust the amplified library volume before separating the beads",
            StepKind.GENERIC, ((amplified, InputRole.TEMPLATE), (volume, InputRole.CONDITION)),
            (adjusted,), changes_molecule=False, source=recovery_source)
    recovery = g.input("pcr_supernatant_conditions", "Magnet for T1-bead separation",
                       MaterialKind.CONDITION, source=recovery_source)
    supernatant = g.product("pcr_supernatant", "Transferred PCR supernatant",
                            MaterialKind.MOLECULAR,state=final,inferred=True)
    t1_beads = g.product("spent_t1", "T1 beads left after PCR supernatant transfer",
                         MaterialKind.WASTE)
    g.react("recover_pcr_supernatant", "Transfer the amplified library off the T1 beads",
            StepKind.CLEANUP, ((adjusted,InputRole.TEMPLATE),(recovery,InputRole.CONDITION)),
            (supernatant,t1_beads),changes_molecule=False)
    g.discard(t1_beads,"Discarded after PCR supernatant transfer, steps 61–62.")
    first_beads = g.input("first_ampure", "0.7× AMPure XP (175 µL for the 250 µL PCR solution)",
                          MaterialKind.SELECTION)
    first_fraction = g.product("first_pcr_bead_fraction","First retained pellet resuspended in Tris",
                               MaterialKind.MOLECULAR,state=final,inferred=True)
    first_waste = g.product("first_pcr_cleanup_waste","First AMPure supernatant and ethanol wash",
                            MaterialKind.WASTE)
    g.react("first_ampure_cleanup", "Recover library DNA on AMPure beads",
            StepKind.CLEANUP, ((supernatant,InputRole.TEMPLATE),(first_beads,InputRole.SELECTION)),
            (first_fraction,first_waste),changes_molecule=False)
    g.discard(first_waste,"Removed in the first AMPure workup.")
    second_beads = g.input("second_ampure", "70 µL fresh AMPure XP after Tris resuspension",
                           MaterialKind.SELECTION)
    library = g.product("library", "indexed in situ Hi-C library",
                        MaterialKind.LIBRARY,state=final,inferred=True,source=LIBRARY_CAVEAT)
    short = g.product("short_products", "Second AMPure supernatant and ethanol washes",
                      MaterialKind.WASTE)
    g.react("final_cleanup", "Repeat AMPure selection and elute the retained library in Tris",
            StepKind.CLEANUP, ((first_fraction,InputRole.TEMPLATE),(second_beads,InputRole.SELECTION)),
            (library,short),changes_molecule=False)
    g.discard(short,"Removed in the second AMPure workup; exact species recovery remains open.")
    run_source = "Rao et al., In Situ Hi-C Protocol, step 70"
    platform = g.input("illumina_platform", "Illumina sequencing platform",
                       MaterialKind.CONDITION, source=run_source)
    submitted = g.product("submitted_library", "Recovered library submitted for Illumina sequencing",
                          MaterialKind.LIBRARY, state=library.state, inferred=library.inferred)
    g.react("submit_library", "Submit the retained Tris eluate for sequencing", StepKind.GENERIC,
            ((library, InputRole.TEMPLATE), (platform, InputRole.CONDITION)), (submitted,),
            changes_molecule=False, source=run_source)
    g.sequence(submitted, SequencingPlan(acquired_roles=REQUIRED_ROLES,
                                       read_uses={"Read 1": "include", "Read 2": "include"},
                                       limitation=SEQUENCING_UNAVAILABLE))
    g.declare_reviewed_scope(tuple(g.steps) + tuple(g.materials), CITATION)
    return g.require_publishable()
