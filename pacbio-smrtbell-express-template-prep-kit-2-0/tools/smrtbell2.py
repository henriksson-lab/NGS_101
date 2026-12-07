"""Topology model for PacBio SMRTbell Express Template Prep Kit 2.0."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Row, Scene, Segment, annotation_rows, oligo, revcomp, strand_row
from dumbbell import (Dumbbell, dumbbell_rows, smrtbell_hairpin_geometry,
                      smrtbell_sequencing_plan)
from endprep import dA_tailed_scene, repair_and_dA_tail
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, StepKind, Terminal

TITLE = "PacBio SMRTbell Express Template Prep Kit 2.0"
NOTES = "01_smrtbell-express-2-0.html"
SOURCE = ('Commercial defining source: PacBio procedure <b>101-693-800 Version 01</b>, '
          '“Preparing gDNA Libraries Using the SMRTbell Express Template Preparation Kit 2.0”; '
          '<a href="https://www.pacb.com/wp-content/uploads/SMRTbell-Express-TPK-2.0-Overview-Large-Insert-gDNA-Library-Prep-Customer-Training.pdf">'
          'PacBio training PN 101-742-500 Version 01</a>, pp. 7 and 9.')
SUMMARY = ("In the guide layout, the polymerase traverses a closed template and can read "
           "both strands repeatedly. Consensus processing combines those passes. The "
           "guide does not supply an observed pass count or read length. The opening "
           "repaired insert gained its 3′ dA during end preparation, shown in the full "
           "workflow. Hairpin ligation encloses those ends before the conditional "
           "local primer contact is shown.")
PRIMER_EVIDENCE = (
    '<a href="https://www.pacb.com/wp-content/uploads/SMRTbell-Express-TPK-2.0-Overview-Multiplexed-Microbial-Library-Prep-Customer-Training.pdf#page=14">'
    'PacBio Express 2.0 multiplexed microbial training</a>, pp. 12–14.')
SAMPLE_SETUP = (
    '<a href="https://www.pacb.com/wp-content/uploads/SMRT_Link_User_Guide_v600.pdf#page=9">'
    'PacBio SMRT Link v6 User Guide</a>, Sample Setup.')
CAVEAT = ("PacBio's February 2019 training document identifies the Overhang Adapter v3 T overhang and A/T ligation. "
          "INFERRED — the primer-annealing view uses the primer sequence PacBio prints in the Express 2.0 "
          "barcoded-adapter training, where the named supplied primer is Sequencing Primer v4. "
          "The large-insert guide names the same primer. Only its local complementary segment is projected "
          "onto the unbarcoded adapter; the rest of the Overhang Adapter v3 hairpin remains schematic. " + PRIMER_EVIDENCE)

INSERT = Construct([Segment("long genomic insert", "X" * 48, placeholder=True)],
                   name="long genomic insert of unassigned exact length")
END_PREP = repair_and_dA_tail(INSERT)
HAIRPIN = "N" * 18
SMRTBELL = Dumbbell(INSERT, HAIRPIN, HAIRPIN, name="SMRTbell 2.0 library",
                    insert_overhang="A", adapter_overhang="T")
FINAL_LIBRARY = Construct([
    Segment("insert strand 1", INSERT.top(), placeholder=True),
    Segment("right hairpin / primer site", HAIRPIN, "r1", placeholder=True),
    Segment("insert strand 2 reverse complement", revcomp(INSERT.top()), placeholder=True),
    Segment("left hairpin / primer site", HAIRPIN, "r1", placeholder=True),
], name="one closed polymerase circuit")
if FINAL_LIBRARY.top() != SMRTBELL.pass_sequence:
    raise AssertionError("the drawn polymerase circuit must follow the closed dumbbell")

SEQ_PRIMERS = ()
SEQUENCING_ENDING = ("A proprietary PacBio sequencing primer anneals within either "
                     "hairpin adapter; polymerase follows the derived closed circuit "
                     "through both insert strands for repeated consensus passes.")
SEQUENCING_UNAVAILABLE = ("The local primer-binding region is inferred from the shared v4 primer. "
                          "The complete Overhang Adapter v3 sequence and binding-site coordinates are unassigned.")
FINAL_CAPTION = ("The ds insert plus two hairpins is one covalently closed path. ** marks "
                 "the four sealed insert–adapter junctions; hairpin bases and drawn "
                 "length are schematic placeholders, while the ligating T is source-reported.")
OVERHANG_REMOVAL = (37, 15)
DAMAGE_REPAIR = (37, 30)
END_PREP_PROGRAM = ((20, 10), (65, 30))
LIGATION = (20, 60)
# Procedure 101-693-800 v01 p. 15: 44 µL (0.45X) AMPure PB beads to the 97 µL
# Reaction Mix 4; no exonuclease step follows ligation in this kit version.
POST_LIGATION_BEADS = (44, 97)
HAIRPIN_END = smrtbell_hairpin_geometry(
    SMRTBELL, statement="PacBio training PN 101-742-500 v01 p. 7 states that Overhang "
    "Adapter v3 has a T overhang; p. 9 specifies A/T ligation. Procedure 101-693-800 "
    "v01 specifies dA-tailed insert ends. The 3-prime pairing follows from these ends; "
    "the proprietary hairpin body remains unspecified.")


# PacBio's training identifies the included primer on slide 12 and depicts it
# on slide 14. The 2019 unbarcoded procedure calls for the same named primer.
PRIMER_V4 = Segment("Sequencing Primer v4", "AACGGAGGAGGAGGA", "r1", inferred=True)
PRIMER_SITE = Segment("complementary region of one adapter loop", revcomp(PRIMER_V4.top),
                      "r1", inferred=True)


def oligos():
    return (oligo("INFERRED — Sequencing Primer v4 assignment", (PRIMER_V4,)),)


def _annealed_rows():
    region = Scene()
    region.strand("local site", [
        Segment("Unknown 5′ continuation", "X" * 5, placeholder=True),
        PRIMER_SITE,
        Segment("Unknown 3′ continuation", "X" * 5, placeholder=True),
    ], label="INFERRED — window within one hairpin", mod5="…", mod3="…")
    region.anneal("primer", (PRIMER_V4,), to="local site",
                  pair=(PRIMER_V4.name, PRIMER_SITE.name), label="Sequencing Primer v4")
    region.note("local site", "The window continues into the same closed template. "
                "Its distance from either insert junction is unassigned.")
    region.arrow("primer", "Extend toward the template’s 5′-side continuation")
    return (*dumbbell_rows(SMRTBELL), *region.rows())


def final_rows():
    return dumbbell_rows(SMRTBELL)


def sections():
    primer_path = [strand_row(FINAL_LIBRARY, "top",
                              prefix="polymerase ---> 5'- ", suffix=" -3'"),
                   *annotation_rows(FINAL_LIBRARY)]
    return [
        ("Remove single-stranded overhangs and repair damage",
         [Row(chunks=[("sheared long duplex  -- overhang removal -->  repaired blunt duplex", None, False)])],
         "DNA Prep Enzyme with diluted DNA Prep Additive and NAD: 37 °C for 15 min; DNA Damage Repair Mix v2: 37 °C for 30 min."),
        ("End-repair and dA-tail", dA_tailed_scene(END_PREP).rows(),
         "End Prep Mix: 20 °C for 10 min, then 65 °C for 30 min."),
        ("Ligate Overhang Adapter v3 hairpins", dumbbell_rows(SMRTBELL),
         "Overhang Adapter v3 is ligated for 60 min at 20 °C. PacBio training "
         "PN 101-742-500 v01 pp. 7, 9 identifies the T overhang and A/T ligation; "
         "the full hairpin sequence remains undisclosed."),
        ("Purify SMRTbell templates", dumbbell_rows(SMRTBELL),
         "0.45X AMPure PB beads (44 µL to the 97 µL ligation); optional BluePippin "
         "size selection followed by 1X AMPure PB. Procedure 101-693-800 v01 has "
         "no post-ligation nuclease step."),
        ("Anneal sequencing primer and bind polymerase", primer_path,
         "The proprietary primer site is present in each hairpin; the path shown is computed from the closed template."),
    ]


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE)
    dna = g.input("dna", "sheared long genomic DNA", MaterialKind.MOLECULAR,
                  state=INSERT, primary=True)
    prep_source = "PacBio 101-693-800 Version 01, pp. 13–14, DNA damage repair and end preparation"
    overhang_removal = g.input("dna_prep_enzyme", "DNA Prep Enzyme", MaterialKind.CATALYST)
    prep_conditions = g.input("dna_prep_conditions", "DNA Prep Additive, NAD and DNA Prep Buffer",
                              MaterialKind.CONDITION)
    trimmed = g.product("overhangs_removed", "Long DNA after overhang removal", MaterialKind.MOLECULAR,
                        state=Scene.duplex(list(INSERT), label="Representative genomic duplex interval"))
    g.react("remove_overhangs", "Remove single-stranded overhangs before damage repair",
            StepKind.END_REPAIR, ((dna, InputRole.TEMPLATE),(overhang_removal, InputRole.CATALYST),
                                  (prep_conditions, InputRole.CONDITION)), (trimmed,), source=prep_source)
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
    g.react("end_prep", "End-repair and dA-tail the damage-repaired DNA",
            StepKind.END_REPAIR,
            ((repaired, InputRole.TEMPLATE), (repair, InputRole.CATALYST)), (tailed,))
    hairpins = g.input("hairpins", "Overhang Adapter v3 hairpins",
                       MaterialKind.ADAPTER, inferred=True,
                       source=SOURCE + " (T overhang known; body bases proprietary)")
    ligase = g.input("ligase", "SMRTbell ligase", MaterialKind.CATALYST)
    closed = g.product("closed", "closed SMRTbell molecules", MaterialKind.MOLECULAR,
                       state=tuple(dumbbell_rows(SMRTBELL)), inferred=True,
                       source=SOURCE + " (hairpin bases proprietary)")
    g.react("ligate", "Ligate a hairpin to each dA-tailed insert end",
            StepKind.LIGATION,
            ((tailed, InputRole.TEMPLATE), (hairpins, InputRole.STRUCTURAL),
             (ligase, InputRole.CATALYST)), (closed,),
            geometry=AdapterLigationGeometry.known(
                "cohesive", tailed.state, *HAIRPIN_END.scenes, statement=HAIRPIN_END.statement))
    beads = g.input("ampure", "0.45× AMPure PB beads", MaterialKind.SELECTION)
    pellet = g.product("bound_beads", "Bead fraction retained after magnetic separation",
                       MaterialKind.MOLECULAR,state=closed.state,inferred=True)
    backup = g.product("unbound", "Cleared 0.45× supernatant saved in another tube",
                       MaterialKind.MOLECULAR)
    g.react("purify", "Bind library to 0.45× AMPure PB and save the cleared supernatant",
            StepKind.CLEANUP, ((closed,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),
            (pellet,backup),changes_molecule=False,
            source="Procedure 101-693-800 v01 p. 15 steps 4–7.")
    g.mark_terminal(Terminal(backup.id,Disposition.STORED,
                             "Source-saved supernatant outside the selected library route."))
    wash_elute = g.input("wash_elute_condition", "Ethanol washes and 11 µL Elution Buffer",
                          MaterialKind.CONDITION)
    library = g.product("library", "Purified SMRTbell library for the route without further size selection",
                        MaterialKind.LIBRARY,state=pellet.state,inferred=True,
                        source=SOURCE + " (hairpin bases proprietary)")
    waste = g.product("beads_and_washes", "Removed ethanol and spent beads", MaterialKind.WASTE)
    g.react("wash_elute", "Wash beads and transfer the SMRTbell eluate", StepKind.CLEANUP,
            ((pellet,InputRole.TEMPLATE),(wash_elute,InputRole.CONDITION)),
            (library,waste),changes_molecule=False,
            source="Procedure 101-693-800 v01 p. 15 steps 8–12.")
    g.discard(waste,"Discarded wash fractions and spent beads. Molecular recovery is unassigned.")
    concentration_source = "PacBio Express 2.0 large-insert gDNA training, DNA Quantification"
    aliquot = g.product("library_quant_aliquot", "Separate SMRTbell concentration aliquot",
                       MaterialKind.QC, state=library.state, inferred=True)
    retained = g.product("library_for_annealing","Purified SMRTbell stock for primer annealing",
                         MaterialKind.LIBRARY,state=library.state,inferred=True)
    g.react("allocate_library_quant","Reserve a reference concentration aliquot",StepKind.SPLIT,
            ((library,InputRole.TEMPLATE),),(aliquot,retained),changes_molecule=False,source=concentration_source)
    fluorometer = g.input("library_qubit","Qubit fluorometer",MaterialKind.CONDITION,source=concentration_source)
    measured = g.product("library_concentration","Reference SMRTbell DNA concentration",MaterialKind.CONDITION)
    assayed = g.product("library_quant_assayed","Separate assayed SMRTbell aliquot",MaterialKind.QC)
    g.react("quantify_library","Measure DNA on the reference Qubit aliquot",StepKind.GENERIC,
            ((aliquot,InputRole.TEMPLATE),(fluorometer,InputRole.CONDITION)),(assayed,measured),
            changes_molecule=False,source=concentration_source)
    g.mark_terminal(Terminal(assayed.id,Disposition.QC,"Separate aliquot for the vendor-recommended concentration check."))
    g.declare_reviewed_scope(("allocate_library_quant",retained.id,fluorometer.id,"quantify_library"),
                             concentration_source)
    primer = g.input("primer_v4", "Sequencing Primer v4", MaterialKind.OLIGO,
                     state=PRIMER_V4, inferred=True, source=PRIMER_EVIDENCE)
    annealed = g.product("annealed", "primer-annealed SMRTbell template", MaterialKind.LIBRARY,
                         state=_annealed_rows(), inferred=True, source=PRIMER_EVIDENCE)
    g.react("anneal_primer", "INFERRED — local Sequencing Primer v4 binding region",
            StepKind.HYBRIDIZATION,
            ((retained, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL),
             (measured, InputRole.CONDITION)),
            (annealed,), source=SOURCE + " " + SAMPLE_SETUP)
    polymerase = g.input("sequencing_polymerase", "Sequel sequencing polymerase chosen in Sample Setup",
                         MaterialKind.MOLECULAR, source=SAMPLE_SETUP)
    bound = g.product("bound", "primer-annealed polymerase–SMRTbell complex",
                      MaterialKind.LIBRARY, state=annealed.state, inferred=True)
    g.react("bind_polymerase", "Bind sequencing polymerase for diffusion loading",
            StepKind.BINDING,
            ((annealed, InputRole.TEMPLATE), (polymerase, InputRole.STRUCTURAL)),
            (bound,), source=SOURCE + " " + SAMPLE_SETUP)
    loading_source = "Procedure 101-693-800 v01 p. 19, Prepare for Sequencing."
    instrument = g.input("sequel_diffusion", "Sequel System diffusion-loading setup",
                         MaterialKind.CONDITION, source=loading_source)
    loaded = g.product("sequencing_complex", "Primer- and polymerase-bound library at acquisition",
                       MaterialKind.LIBRARY, state=bound.state, inferred=True)
    g.react("submit_diffusion_load", "Present the bound SMRTbell library for diffusion loading",
            StepKind.GENERIC, ((bound, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
            (loaded,), changes_molecule=False, source=loading_source)
    g.declare_reviewed_scope((instrument.id, "submit_diffusion_load", loaded.id), loading_source)
    g.sequence(loaded, smrtbell_sequencing_plan(
        SMRTBELL, FINAL_LIBRARY, limitation=SEQUENCING_UNAVAILABLE))
    g.declare_reviewed_scope(("dna", "repair", "end_prep", "hairpins", "ligase",
                              "ligate", "ampure", "purify", "unbound", "wash_elute_condition", "wash_elute",
                              "library", "primer_v4",
                              "anneal_primer", "sequencing_polymerase", "bind_polymerase", "bound"),
                             SOURCE + " " + SAMPLE_SETUP + " " + PRIMER_EVIDENCE)
    return g.require_publishable()
