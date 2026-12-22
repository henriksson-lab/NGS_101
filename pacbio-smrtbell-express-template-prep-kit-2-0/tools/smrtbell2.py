"""Topology model for PacBio SMRTbell Express Template Prep Kit 2.0."""
from __future__ import annotations
from dataclasses import replace
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from chemdraw import Construct, HairpinCapVisual, Scene, Segment, oligo, revcomp
from dumbbell import Dumbbell, smrtbell_sequencing_plan
import pacbio
from endprep import dA_tailed_scene, repair_and_dA_tail
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, StepKind, Terminal

TITLE = "PacBio SMRTbell Express Template Prep Kit 2.0"
NOTES = "01_smrtbell-express-2-0.html"
SOURCE = ('Commercial defining source: PacBio procedure <b>101-693-800 Version 01</b>, '
          '“Preparing gDNA Libraries Using the SMRTbell Express Template Preparation Kit 2.0”; '
          '<a href="https://www.pacb.com/wp-content/uploads/SMRTbell-Express-TPK-2.0-Overview-Large-Insert-gDNA-Library-Prep-Customer-Training.pdf">'
          'PacBio training PN 101-742-500 Version 01</a>, pp. 7 and 9.')
PRIMER_EVIDENCE = (
    '<a href="https://web.archive.org/web/20240423100327id_/http://www.pacb.com/wp-content/uploads/SMRTbell-Express-TPK-2.0-Overview-Multiplexed-Microbial-Library-Prep-Customer-Training.pdf#page=14">'
    'PacBio Express 2.0 multiplexed microbial training</a>, pp. 12–14.')
KIT_SDS = "https://www.pacb.com/wp-content/uploads/SDS-SMRTbell-Express-Template-Prep-Kit-2.0.pdf"
KIT_SOURCE = "PacBio Express Template Prep 2.0 SDS 101-692-200 Rev01, October 2018, p. 1"
ADAPTER_STOCK = "101-654-000"
PRIMER_STOCK = "101-654-600"
SAMPLE_SETUP = (
    '<a href="https://www.pacb.com/wp-content/uploads/SMRT_Link_User_Guide_v600.pdf#page=9">'
    'PacBio SMRT Link v6 User Guide</a>, Sample Setup.')

INSERT = Construct([Segment("long genomic insert", "X" * 48, placeholder=True)],
                   name="long genomic insert (length varies by molecule)")
END_PREP = repair_and_dA_tail(INSERT)
# Overhang Adapter v3's body is not printed by PacBio. Under the 2026-12-20 standard-chemistry
# rule the closed molecule is drawn with the widely published SMRTbell overhang hairpin
# (8-base TCTCTCTC stem and the 27-base loop that PacBio's own Express 2.0 training prints for
# its barcoded designs), marked inferred. The hairpin's 3′ dT is carried as "Adapter dT".
HAIRPIN = pacbio.SMRTBELL_OVERHANG_BODY
STEM = pacbio.SMRTBELL_STEM - 1
# The sealed dA/dT pairs belong to the extended duplex. Two dA bases come from
# the insert and two dT bases come from the caps, with no free 3′ end remaining.
SEALED_DUPLEX = Construct([Segment("Adapter dT", "T"), *INSERT, Segment("Insert dA", "A")],
                          name="Long genomic duplex with the paired cap contacts")
SMRTBELL = Dumbbell(SEALED_DUPLEX, HAIRPIN, HAIRPIN, name="SMRTbell 2.0 library",
                    insert_overhang="", adapter_overhang="",
                    left_stem_length=STEM, right_stem_length=STEM)
FINAL_LIBRARY = Construct([
    *SEALED_DUPLEX,
    Segment("right hairpin (standard SMRTbell, inferred)", HAIRPIN, "r1", inferred=True),
    Segment("opposite adapter dT", "T"),
    Segment("insert strand 2 reverse complement", revcomp(INSERT.top()), placeholder=True),
    Segment("opposite insert dA", "A"),
    Segment("left hairpin (standard SMRTbell, inferred)", HAIRPIN, "r1", inferred=True),
], name="one closed polymerase circuit")
if FINAL_LIBRARY.top() != SMRTBELL.pass_sequence:
    raise AssertionError("the drawn polymerase circuit must follow the closed dumbbell")

SEQUENCING_UNAVAILABLE = ("Both hairpins are drawn as the standard SMRTbell overhang hairpin and the "
                          "Sequencing Primer v4 contact is computed on its loop; both are inferred because "
                          "PacBio does not print the Overhang Adapter v3 body.")
OVERHANG_REMOVAL = (37, 15)
DAMAGE_REPAIR = (37, 30)
END_PREP_PROGRAM = ((20, 10), (65, 30))
LIGATION = (20, 60)
# Procedure 101-693-800 v01 p. 15: 44 µL (0.45X) AMPure PB beads to the 97 µL
# Reaction Mix 4; no exonuclease step follows ligation in this kit version.
POST_LIGATION_BEADS = (44, 97)
HAIRPIN_END = reported_adapter_end(
    "Overhang Adapter v3", kind="cohesive", polarity="3-prime", terminal_sequence="T",
    statement="PacBio training PN 101-742-500 v01 p. 7 states that Overhang "
    "Adapter v3 has a T overhang; p. 9 specifies A/T ligation. Procedure 101-693-800 "
    "v01 specifies dA-tailed insert ends. The 3-prime pairing follows from these ends; "
    "the proprietary hairpin body remains unspecified.")


# PacBio's training identifies the included primer on slide 12 and depicts it
# on slide 14. The 2019 unbarcoded procedure calls for the same named primer.
PRIMER_V4 = Segment("Sequencing Primer v4", "AACGGAGGAGGAGGA", "r1", inferred=True)
PRIMER_SITE = Segment("complementary region of one adapter loop", revcomp(PRIMER_V4.top),
                      "r1", inferred=True)
# Both barcoded architectures on PacBio 101-742-600 v04 slide 14 have this
# 27-base loop. This is a comparator, separate from unbarcoded adapter 101-654-000.
BARCODED_REFERENCE_LOOP = "TTTTCCTCCTCCTCCGTTGTTGTTGTT"


def oligos():
    return (oligo("INFERRED — Sequencing Primer v4 assignment", (PRIMER_V4,)),)


def closed_template_rows():
    rows = SMRTBELL.rows()
    for row in rows:
        if isinstance(row.visual, tuple):
            row.visual = tuple(replace(visual, title=f"{visual.side} hairpin at the paired dA/dT contact")
                               if isinstance(visual, HairpinCapVisual) else visual for visual in row.visual)
    return rows


def local_primer_rows():
    region = Scene()
    before, after = HAIRPIN.split(PRIMER_SITE.top)
    region.strand("local site", [
        Segment("hairpin stem and loop before the contact", before, "r1", inferred=True),
        PRIMER_SITE,
        Segment("loop end and stem after the contact", after, "r1", inferred=True),
    ], label="INFERRED — one standard SMRTbell hairpin", mod5="…", mod3="…")
    region.anneal("primer", (PRIMER_V4,), to="local site",
                  pair=(PRIMER_V4.name, PRIMER_SITE.name), label="Sequencing Primer v4")
    region.note("local site", "The window continues into the same closed template. "
                "On the standard hairpin the contact lies within the 27-base loop (inferred).")
    region.arrow("primer", "Extend toward the template’s 5′-side continuation")
    return region.rows()


def barcoded_reference_rows():
    region = Scene()
    before, after = BARCODED_REFERENCE_LOOP.split(PRIMER_SITE.top)
    region.strand("reference loop", (
        Segment("Comparator loop before contact", before),
        replace(PRIMER_SITE, name="Published comparator loop contact", inferred=False),
        Segment("Comparator loop after contact", after),
    ), label="27-base loop in both illustrated barcoded adapter designs", mod5="…", mod3="…")
    region.anneal("reference primer", (PRIMER_V4,), to="reference loop",
                  pair=(PRIMER_V4.name, "Published comparator loop contact"))
    return region.rows()


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE)
    dna = g.input("dna", "Sheared human genomic DNA", MaterialKind.MOLECULAR,
                  state=INSERT, primary=True)
    input_source = "PacBio 101-693-800 Version 01, pp. 11–13, concentrate sheared DNA"
    input_beads = g.input("concentration_beads", "0.45× AMPure PB beads", MaterialKind.SELECTION)
    concentrate = g.product("concentrated_eluate", "Concentrated sheared genomic DNA eluted in 46 µL",
                            MaterialKind.MOLECULAR, state=dna.state)
    input_dna = g.product("concentrated_dna", "Concentrated sheared DNA retained for end preparation",
                          MaterialKind.MOLECULAR, state=dna.state)
    input_saved = g.product("saved_input_supernatant", "Saved bead-concentration supernatant", MaterialKind.MOLECULAR)
    input_waste = g.product("input_cleanup_waste", "Removed washes and spent input cleanup beads", MaterialKind.WASTE)
    g.react("concentrate_input", "Concentrate sheared DNA and recover the bead eluate", StepKind.CLEANUP,
            ((dna, InputRole.TEMPLATE), (input_beads, InputRole.SELECTION)), (concentrate, input_saved, input_waste),
            changes_molecule=False, source=input_source)
    g.mark_terminal(Terminal(input_saved.id, Disposition.STORED, "Source-saved concentration supernatant."))
    g.discard(input_waste, "Discarded washes and spent concentration beads.")
    aliquot = g.product("sheared_dna_qc", "1 µL concentrated genomic DNA for input QC",
                        MaterialKind.QC, state=concentrate.state)
    g.react("reserve_input_qc", "Reserve a small analytical sample from the concentrated eluate", StepKind.SPLIT,
            ((concentrate, InputRole.TEMPLATE),), (input_dna, aliquot),
            changes_molecule=False, source=input_source)
    elution_buffer = g.input("qc_elution_buffer", "Elution Buffer 100-159-800", MaterialKind.CONDITION, source=KIT_SOURCE)
    diluted_input = g.product("diluted_input_qc", "Separate 1:10 input QC dilution",
                              MaterialKind.QC, state=aliquot.state)
    g.react("dilute_input_qc", "Dilute the reserved input aliquot in Elution Buffer", StepKind.GENERIC,
            ((aliquot, InputRole.TEMPLATE), (elution_buffer, InputRole.CONDITION)), (diluted_input,),
            changes_molecule=False, source=input_source)
    fluorometer = g.input("library_qubit", "Qubit fluorometer and dsDNA HS assay", MaterialKind.CONDITION,
                          source=input_source)
    measured_input = g.product("input_qc_measurement", "Measured sheared DNA concentration", MaterialKind.CONDITION)
    assayed_input = g.product("assayed_input_qc", "Input DNA aliquot consumed by Qubit", MaterialKind.QC)
    qc_remainder = g.product("remaining_input_qc_dilution", "Remaining diluted sample for possible PFGE",
                             MaterialKind.QC, state=diluted_input.state)
    g.react("quantify_sheared_input", "Measure one microliter of the diluted input and retain the rest for possible sizing",
            StepKind.GENERIC, ((diluted_input, InputRole.TEMPLATE), (fluorometer, InputRole.CONDITION)),
            (assayed_input, qc_remainder, measured_input), changes_molecule=False, source=input_source)
    g.mark_terminal(Terminal(assayed_input.id, Disposition.QC, "Separate input concentration measurement."))
    g.mark_terminal(Terminal(qc_remainder.id, Disposition.QC, "Remaining 9 µL is available for optional PFGE."))
    g.declare_reviewed_scope((input_beads.id, "concentrate_input", input_dna.id, "reserve_input_qc",
                              "dilute_input_qc", "quantify_sheared_input"), input_source)
    prep_source = "PacBio 101-693-800 Version 01, pp. 13–14, DNA damage repair and end preparation"
    overhang_removal = g.input("dna_prep_enzyme", "DNA Prep Enzyme", MaterialKind.CATALYST)
    prep_conditions = g.input("dna_prep_conditions", "DNA Prep Additive, NAD and DNA Prep Buffer",
                              MaterialKind.CONDITION)
    trimmed = g.product("overhangs_removed", "Long DNA after overhang removal", MaterialKind.MOLECULAR,
                        state=Scene.duplex(list(INSERT), label="Representative genomic duplex interval"))
    g.react("remove_overhangs", "Remove single-stranded overhangs before damage repair",
            StepKind.END_REPAIR, ((input_dna, InputRole.TEMPLATE),(overhang_removal, InputRole.CATALYST),
                                  (prep_conditions, InputRole.CONDITION), (measured_input, InputRole.CONDITION)),
            (trimmed,), source=prep_source)
    damage_mix = g.input("dna_damage_repair", "DNA Damage Repair Mix v2", MaterialKind.CATALYST)
    repaired = g.product("damage_repaired", "Damage-repaired genomic duplex", MaterialKind.MOLECULAR,
                          state=trimmed.state)
    g.react("repair_damage", "Repair damage in the same overhang-removal mixture",
            StepKind.END_REPAIR, ((trimmed, InputRole.TEMPLATE),(damage_mix, InputRole.CATALYST)),
            (repaired,), source=prep_source)
    repair = g.input("repair", "End Prep Mix", MaterialKind.CATALYST)
    g.declare_reviewed_scope((overhang_removal.id,prep_conditions.id,damage_mix.id,
                              "remove_overhangs","repair_damage"),prep_source)
    end_view = dA_tailed_scene(END_PREP, label="Long insert with opposed 3′ dA ends")
    end_view.note("top", "Schematic insert width; ligation-ready 5′ phosphorylation inferred.")
    tailed = g.product("tailed", "repaired dA-tailed long DNA",
                       MaterialKind.MOLECULAR, state=end_view, chemical_state=END_PREP)
    g.react("end_prep", "End Prep adds a 3′ dA at each end of the repaired duplex",
            StepKind.END_REPAIR,
            ((repaired, InputRole.TEMPLATE), (repair, InputRole.CATALYST)), (tailed,))
    hairpins = g.input("hairpins", f"Overhang Adapter v3 ({ADAPTER_STOCK})",
                       MaterialKind.ADAPTER, state=HAIRPIN_END.scenes[0], source=KIT_SOURCE)
    ligase = g.input("ligase", "Ligation Mix 101-654-100", MaterialKind.CATALYST, source=KIT_SOURCE)
    additive = g.input("ligation_additive", "Ligation Additive 101-654-200", MaterialKind.CONDITION, source=KIT_SOURCE)
    enhancer = g.input("ligation_enhancer", "Ligation Enhancer 101-654-300", MaterialKind.CONDITION, source=KIT_SOURCE)
    closed = g.product("closed", "Closed SMRTbell molecules within the ligation mixture",
                       MaterialKind.MOLECULAR, state=tuple(closed_template_rows()), chemical_state=SMRTBELL,
                       inferred=True, source=SOURCE)
    adapter_end, = hairpins.state.overhangs
    ligation_contacts = tuple((adapter_end, insert_end) for insert_end in tailed.state.overhangs)
    g.react("ligate", "Two hairpins join both insert strands into a closed path",
            StepKind.LIGATION,
            ((tailed, InputRole.TEMPLATE), (hairpins, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST),
             (additive, InputRole.CONDITION), (enhancer, InputRole.CONDITION)), (closed,),
            geometry=AdapterLigationGeometry.known(
                "cohesive", tailed.state, hairpins.state, contact_pairs=ligation_contacts,
                statement=HAIRPIN_END.statement))
    g.declare_reviewed_scope((hairpins.id, ligase.id, additive.id, enhancer.id), KIT_SOURCE)
    beads = g.input("ampure", "0.45× AMPure PB beads", MaterialKind.SELECTION)
    pellet = g.product("bound_beads", "Bead fraction retained after magnetic separation",
                       MaterialKind.MOLECULAR,state=closed.state,inferred=True)
    backup = g.product("unbound", "Cleared 0.45× supernatant saved in another tube",
                       MaterialKind.MOLECULAR)
    g.react("purify", "Retain the SMRTbell molecules on AMPure PB beads",
            StepKind.CLEANUP, ((closed,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),
            (pellet,backup),changes_molecule=False,
            source="Procedure 101-693-800 v01 p. 15 steps 4–7.")
    g.mark_terminal(Terminal(backup.id,Disposition.STORED,
                             "Source-saved supernatant outside the selected library route."))
    wash_elute = g.input("wash_elute_condition", "Ethanol washes and 11 µL Elution Buffer",
                          MaterialKind.CONDITION)
    library = g.product("library", "Purified SMRTbell library for the route without further size selection",
                        MaterialKind.LIBRARY,state=pellet.state,inferred=True,
                        source=SOURCE + " (stem and loop drawn as the standard SMRTbell hairpin, inferred)")
    waste = g.product("beads_and_washes", "Removed ethanol and spent beads", MaterialKind.WASTE)
    g.react("wash_elute", "Elute the SMRTbells from the AMPure PB beads for primer annealing",
            StepKind.CLEANUP,
            ((pellet,InputRole.TEMPLATE),(wash_elute,InputRole.CONDITION)),
            (library,waste),changes_molecule=False,
            source="Procedure 101-693-800 v01 p. 15 steps 8–12.")
    g.discard(waste,"Discarded wash fractions and spent beads. The procedure does not report molecular recovery.")
    concentration_source = "PacBio 101-693-800 Version 01, p. 16, recovered-library quantification"
    aliquot = g.product("library_quant_aliquot", "1 µL recovered SMRTbell library for concentration measurement",
                       MaterialKind.QC, state=library.state, inferred=True)
    retained = g.product("library_for_annealing","Purified SMRTbell stock for primer annealing",
                         MaterialKind.LIBRARY,state=library.state,inferred=True)
    g.react("allocate_library_quant","Reserve a reference concentration aliquot",StepKind.SPLIT,
            ((library,InputRole.TEMPLATE),),(aliquot,retained),changes_molecule=False,source=concentration_source)
    diluted_qc = g.product("diluted_library_aliquot", "Separate 1:10 Qubit aliquot", MaterialKind.QC, state=aliquot.state)
    g.react("dilute_library_quant", "Dilute the reserved aliquot separately",
            StepKind.GENERIC, ((aliquot, InputRole.TEMPLATE), (elution_buffer, InputRole.CONDITION)),
            (diluted_qc,), changes_molecule=False, source=concentration_source)
    measured = g.product("library_concentration","Reference SMRTbell DNA concentration",MaterialKind.CONDITION)
    assayed = g.product("library_quant_assayed","Separate assayed SMRTbell aliquot",MaterialKind.QC)
    g.react("quantify_library","Measure DNA on the reference Qubit aliquot",StepKind.GENERIC,
            ((diluted_qc, InputRole.TEMPLATE), (fluorometer, InputRole.CONDITION)), (assayed, measured),
            changes_molecule=False,source=concentration_source)
    g.mark_terminal(Terminal(assayed.id,Disposition.QC,"Separate aliquot for the vendor-recommended concentration check."))
    g.declare_reviewed_scope(("allocate_library_quant", retained.id, elution_buffer.id, "dilute_library_quant",
                              fluorometer.id, "quantify_library"),
                             concentration_source)
    primer = g.input("primer_v4", f"Sequencing Primer v4 ({PRIMER_STOCK})", MaterialKind.OLIGO,
                     state=PRIMER_V4, inferred=True, source=KIT_SOURCE + " " + PRIMER_EVIDENCE)
    primer_buffer = g.input("primer_buffer", "10X Primer Buffer v2 (001-560-849)",
                            MaterialKind.CONDITION, source=KIT_SOURCE)
    setup_source = "SMRT Link v6 Sample Setup, printed pp. 8–9, steps 4–18"
    setup = g.input("sequel_sample_setup",
                    "Sequel Sample Setup with library volume, average insert size, Primer v4, "
                    "selected binding kit and diffusion loading",
                    MaterialKind.CONDITION, source=setup_source)
    polymerase = g.input("sequencing_polymerase", "Sequel sequencing polymerase chosen in Sample Setup",
                         MaterialKind.MOLECULAR, source=SAMPLE_SETUP)
    conditions = g.product("calculated_sample_setup", "Library-specific annealing and binding conditions",
                           MaterialKind.CONDITION, source=setup_source)
    g.react("calculate_sample_setup", "Calculate Sequel annealing and binding conditions",
            StepKind.GENERIC, ((setup, InputRole.CONDITION), (measured, InputRole.CONDITION)),
            (conditions,), changes_molecule=False, source=setup_source)
    g.declare_reviewed_scope((setup.id, conditions.id, "calculate_sample_setup"), setup_source)
    annealed = g.product("annealed", "Primer-annealed SMRTbell template", MaterialKind.LIBRARY,
                         state=(*closed_template_rows(), *local_primer_rows()), inferred=True,
                         chemical_state=SMRTBELL, source=PRIMER_EVIDENCE)
    g.react("anneal_primer", "INFERRED — Sequencing Primer v4 anneals within a hairpin",
            StepKind.HYBRIDIZATION,
            ((retained, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL),
             (primer_buffer, InputRole.CONDITION), (conditions, InputRole.CONDITION)),
            (annealed,), source=SOURCE + " " + SAMPLE_SETUP)
    bound = g.product("bound", "primer-annealed polymerase–SMRTbell complex",
                      MaterialKind.LIBRARY, state=annealed.state, inferred=True)
    g.react("bind_polymerase", "Bind sequencing polymerase for diffusion loading",
            StepKind.BINDING,
            ((annealed, InputRole.TEMPLATE), (polymerase, InputRole.STRUCTURAL),
             (conditions, InputRole.CONDITION)),
            (bound,), source=SOURCE + " " + SAMPLE_SETUP)
    loading_source = ("Procedure 101-693-800 v01 p. 19 and PacBio large-insert training "
                      "101-742-500 Version 01 p. 23 (non-size-selected library recommendation).")
    instrument = g.input("sequel_diffusion", "Sequel System diffusion-loading setup",
                         MaterialKind.CONDITION, source=loading_source)
    loaded = g.product("sequencing_complex", "Primer- and polymerase-bound library at acquisition",
                       MaterialKind.LIBRARY, state=bound.state, inferred=True, chemical_state=SMRTBELL)
    g.react("submit_diffusion_load", "Present the bound SMRTbell library for diffusion loading",
            StepKind.GENERIC, ((bound, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
            (loaded,), changes_molecule=False, source=loading_source)
    g.declare_reviewed_scope((instrument.id, "submit_diffusion_load", loaded.id), loading_source)
    g.sequence(loaded, smrtbell_sequencing_plan(
        SMRTBELL, FINAL_LIBRARY, limitation=SEQUENCING_UNAVAILABLE))
    g.declare_reviewed_scope(("dna", "repair", "end_prep",
                              "ligate", "ampure", "purify", "unbound", "wash_elute_condition", "wash_elute",
                              "library", "primer_v4", "primer_buffer",
                              "anneal_primer", "sequencing_polymerase", "bind_polymerase", "bound"),
                             SOURCE + " " + SAMPLE_SETUP + " " + PRIMER_EVIDENCE)
    return g.require_publishable()
