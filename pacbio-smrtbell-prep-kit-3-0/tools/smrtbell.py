"""Topology model for PacBio SMRTbell prep kit 3.0 libraries."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Construct, Scene, Segment, feature, strand_row
from adapter_ligation import AdapterLigationGeometry
from dumbbell import (Dumbbell, smrtbell_circuit, smrtbell_hairpin_geometry,
                      smrtbell_sequencing_plan)
from endprep import dA_tailed_scene, repair_and_dA_tail
from protocol_graph import Disposition, Highlight, InputRole, MaterialKind, ProtocolGraph, StepKind, Terminal


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    return Segment(name=name, top=top, tag=tag, **kw)


INSERT = Construct([seg("genomic insert", "X" * 48, placeholder=True)],
                   name="genomic insert of unassigned exact length")
END_PREP = repair_and_dA_tail(INSERT)
# Full current adapter bases are proprietary. N is molecularly unknown DNA, not a guessed
# sequence; the terminal T overhang is represented separately by Dumbbell.
HAIRPIN_PLACEHOLDER = "N" * 18
SMRTBELL = Dumbbell(INSERT, HAIRPIN_PLACEHOLDER, HAIRPIN_PLACEHOLDER,
                    name="SMRTbell library", insert_overhang="A", adapter_overhang="T",
                    # Derived from the dA-tailed insert; neither inspected source prints it.
                    overhang_inferred=True)
INDEX_SOURCE = ("https://www.pacb.com/wp-content/uploads/Technical-overview-"
                "PureTarget-repeat-expansion-panel-library-preparation-using-PureTarget-kit.pdf#page=39")
PLATE_96A_BC2002 = Segment(
    "bc2002 index core", "TGCATGTCATGAGTAT", "cbc",
    feature=feature("smrtbell_adapter_index", "sample_index", "fixed",
                    note="Representative choice from SMRTbell adapter plate 96A."),
)
END_PREP_TIMES = ((37, 30), (65, 5))
LIGATION = (20, 30)
NUCLEASE = (37, 15)
# Procedure 102-166-600 Rev09 steps 5.9-5.22: 95 uL (1X) SMRTbell cleanup beads after
# ligation; steps 7.1-7.14: 3.1X (155 uL) of 35% v/v AMPure PB after nuclease treatment.
POST_LIGATION_BEADS_UL = 95
SIZE_SELECTION_BEADS = (3.1, 35)
FINAL_LIBRARY = None
SEQUENCING_UNAVAILABLE = ("The kit guide names the sequencing primer and SMRTbell "
                          "adapter but does not disclose their current bases.")
HAIRPIN_END = smrtbell_hairpin_geometry(
    SMRTBELL,
    statement="Procedure 102-166-600 Rev09 section 4 (Repair and A-tailing) and training "
    "102-390-900 Rev03 p. 6 (3-prime A drawn on both insert strands; adapter design "
    "'Overhang') establish dA-tailed inserts and an overhang adapter. The adapter's "
    "complementary 3-prime T is inferred from that pairing; neither inspected source "
    "prints the adapter terminal base or body.")


def end_prep_scene():
    scene = dA_tailed_scene(END_PREP)
    scene.note("top", "Schematic insert width; ligation-ready 5′ phosphate inferred.")
    return scene


def polymerase_cycle() -> Construct:
    return smrtbell_circuit(SMRTBELL)


FINAL_LIBRARY = polymerase_cycle()


def barcoded_terminal_view():
    view = Scene()
    view.strand("index core", [
        Segment("Unknown adapter flank", "X" * 5, placeholder=True),
        PLATE_96A_BC2002,
        Segment("Unknown opposite flank", "X" * 5, placeholder=True),
    ], label="Plate 96A bc2002 core in vendor order", mod5="…", mod3="…")
    view.note("index core", "The selected index occurs in both adapters. Its position and "
              "traversal direction within each complete hairpin remain unassigned.")
    return view


def ligation_product_rows():
    return (strand_row(FINAL_LIBRARY), *barcoded_terminal_view().rows())


def protocol_graph():
    authority = ('Commercial protocol: PacBio WGS/metagenome procedure '
                 '<a href="https://www.pacb.com/wp-content/uploads/Procedure-checklist-Preparing-whole-genome-and-metagenome-libraries-using-SMRTbell-prep-kit-3.0.pdf">102-166-600 Rev09</a>.')
    g = ProtocolGraph("PacBio SMRTbell prep kit 3.0", authority=authority)
    dna = g.input("dna", "Sheared genomic DNA; guide recommends 15–20 kb", MaterialKind.MOLECULAR,
                  state=INSERT, primary=True)
    repair = g.input("repair", "damage-repair, end-repair and dA-tailing enzymes",
                     MaterialKind.CATALYST)
    tailed = g.product("tailed", "repaired dA-tailed genomic inserts",
                       MaterialKind.MOLECULAR, state=end_prep_scene(), chemical_state=END_PREP)
    g.react("end_prep", "Repair DNA damage and ends, and dA-tail",
            StepKind.END_REPAIR,
            ((dna, InputRole.TEMPLATE), (repair, InputRole.CATALYST)), (tailed,))
    hairpins = g.input("hairpins", "Selected overhang hairpin adapter, plate 96A bc2002",
                       MaterialKind.ADAPTER, inferred=True, state=barcoded_terminal_view(),
                       source=authority + " (adapter bases proprietary; 3-prime T inferred)")
    ligase = g.input("ligase", "SMRTbell ligase", MaterialKind.CATALYST)
    closed = g.product("closed", "closed SMRTbell molecules", MaterialKind.MOLECULAR,
                       state=ligation_product_rows(), inferred=True,
                       source=authority + " (indexed adapter option: " + INDEX_SOURCE + ")")
    g.react("ligate", "INFERRED indexed example — ligate one hairpin to each insert end", StepKind.LIGATION,
            ((tailed, InputRole.TEMPLATE), (hairpins, InputRole.STRUCTURAL),
             (ligase, InputRole.CATALYST)), (closed,), geometry=AdapterLigationGeometry.known(
                 "cohesive", tailed.state, *HAIRPIN_END.scenes, statement=HAIRPIN_END.statement))
    beads1 = g.input("cleanup_beads", "1X SMRTbell cleanup beads (95 µL)",
                     MaterialKind.CONDITION)
    ligated = g.product("ligated", "bead-purified ligation products",
                        MaterialKind.MOLECULAR, state=closed.state, inferred=True,
                        source=authority + " (hairpin bases proprietary)")
    lig_sup = g.product("ligation_supernatant", "ligation supernatant",
                        MaterialKind.WASTE)
    g.react("ligation_cleanup", "Purify ligation with 1X SMRTbell cleanup beads",
            StepKind.CLEANUP,
            ((closed, InputRole.TEMPLATE), (beads1, InputRole.CONDITION)),
            (ligated, lig_sup), changes_molecule=False,
            reason="Procedure 102-166-600 Rev09 steps 5.9-5.22; supernatant discarded.")
    g.discard(lig_sup, "discarded supernatant of the 1X SMRTbell bead cleanup")
    nuclease = g.input("nuclease", "Nuclease mix", MaterialKind.CATALYST)
    nuclease_buffer = g.input("nuclease_buffer", "Nuclease buffer", MaterialKind.CONDITION)
    g.declare_reviewed_scope((nuclease_buffer.id,), authority + " §6.1")
    treated = g.product("treated", "Nuclease-treated mixture with retained closed SMRTbells",
                        MaterialKind.MOLECULAR, state=closed.state, inferred=True,
                        source=authority + " (hairpin bases proprietary)")
    g.react("remove_linear", "Digest susceptible DNA in the ligation mixture", StepKind.DIGESTION,
            ((ligated, InputRole.TEMPLATE), (nuclease, InputRole.CATALYST),
             (nuclease_buffer, InputRole.CONDITION)),
            (treated,), source=authority + " Sections 6.7–6.8 and 7",
            reason="The treatment changes susceptible species. Nuclease and digestion products are carried to cleanup.")
    ampure = g.input("ampure", "3.1X (155 µL) 35% v/v AMPure PB beads",
                     MaterialKind.SELECTION, source=authority)
    library = g.product("library", "size-selected SMRTbell library",
                        MaterialKind.LIBRARY, state=closed.state, inferred=True,
                        source=authority + " (hairpin bases proprietary)")
    short = g.product("short_fraction",
                      "Supernatant and washes containing excluded species and residual nuclease",
                      MaterialKind.WASTE)
    g.react("size_select", "Diluted AMPure PB bead cleanup and size selection",
            StepKind.CLEANUP,
            ((treated, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)),
            (library, short), changes_molecule=False,
            reason="Procedure 102-166-600 Rev09 section 7 and step 6.8; libraries <10 kb "
                   "use a 1X SMRTbell bead cleanup instead (not drawn).")
    g.discard(short, "not retained by the 3.1X 35% AMPure PB beads")
    abc_source = "PacBio 102-166-600 Rev09, section 8, Revio SPRQ branch"
    seq_primer = g.input("abc_primer", "Standard sequencing primer", MaterialKind.OLIGO,
                         source=abc_source)
    annealing = g.input("abc_annealing_buffer", "Annealing buffer", MaterialKind.CONDITION,
                        source=abc_source)
    primed = g.product("primed_smrtbells", "Prepared SMRTbells with annealed primer",
                       MaterialKind.MOLECULAR,state=library.state)
    g.react("anneal_for_sequencing", "Anneal the standard sequencing primer", StepKind.HYBRIDIZATION,
            ((library,InputRole.TEMPLATE),(seq_primer,InputRole.STRUCTURAL),
             (annealing,InputRole.CONDITION)), (primed,),source=abc_source)
    enzyme = g.input("sequencing_polymerase", "Sequencing polymerase dilution in polymerase buffer",
                     MaterialKind.MOLECULAR,source=abc_source)
    bound = g.product("polymerase_bound", "Polymerase-bound SMRTbells and free enzyme",
                      MaterialKind.MOLECULAR,state=primed.state)
    g.react("bind_sequencing_polymerase", "Bind sequencing polymerase to the primed library",
            StepKind.BINDING, ((primed,InputRole.TEMPLATE),(enzyme,InputRole.STRUCTURAL)),
            (bound,),source=abc_source)
    beads = g.input("binding_cleanup_beads", "1× SMRTbell cleanup beads", MaterialKind.SELECTION,
                    source=abc_source)
    buffer = g.input("abc_loading_buffer", "Revio SPRQ Loading buffer", MaterialKind.CONDITION,
                     source=abc_source)
    cleaned = g.product("binding_eluate", "Recovered polymerase-bound library in Loading buffer",
                        MaterialKind.MOLECULAR,state=bound.state)
    excluded = g.product("binding_cleanup_waste", "Excluded free polymerase and post-elution beads",
                         MaterialKind.WASTE)
    g.react("binding_cleanup", "Remove excess polymerase and elute in Loading buffer",
            StepKind.CLEANUP, ((bound,InputRole.TEMPLATE),(beads,InputRole.SELECTION),
                               (buffer,InputRole.CONDITION)), (cleaned,excluded),
            changes_molecule=False,source=abc_source)
    g.discard(excluded,"Source workup fractions; individual occupancy and recovery unassigned.")
    conditioned = g.product("revio_library", "Revio library retained for loading calculation",
                            MaterialKind.LIBRARY,state=cleaned.state)
    qc = g.product("binding_qc", "1 µL polymerase-bound library for Qubit dsDNA HS",
                   MaterialKind.QC, state=cleaned.state)
    g.react("allocate_binding_qc", "Separate the post-binding Qubit sample", StepKind.SPLIT,
            ((cleaned,InputRole.TEMPLATE),), (conditioned,qc),changes_molecule=False,source=abc_source)
    assay = g.input("binding_qubit", "Qubit dsDNA HS measurement",
                    MaterialKind.CONDITION, source=abc_source)
    measured = g.product("binding_concentration", "Measured post-binding concentration",
                         MaterialKind.QC)
    g.react("measure_binding_qc", "Measure the separate post-binding Qubit sample",
            StepKind.GENERIC, ((qc,InputRole.TEMPLATE),(assay,InputRole.CONDITION)),
            (measured,), changes_molecule=False, source=abc_source)
    g.mark_terminal(Terminal(measured.id,Disposition.QC,
                             "The concentration informs the external SMRT Link calculation."))
    g.declare_reviewed_scope(("binding_qubit", "measure_binding_qc"), abc_source)
    g.annotate(Highlight(
        "measure_binding_qc", "Revio measurement and loading calculation",
        "Rev09 steps 8.23–8.24 specify a Qubit dsDNA HS analytical sample and "
        "use SMRT Link for the final dilution calculation. The guide excludes Qubit Flex "
        "for polymerase-bound library measurements in Loading buffer."))
    g.sequence(conditioned, smrtbell_sequencing_plan(
        SMRTBELL, FINAL_LIBRARY,
        limitation=SEQUENCING_UNAVAILABLE + " Revio samples proceed to SMRT Link for the final loading dilution."))
    g.declare_reviewed_scope(("abc_primer", "abc_annealing_buffer", "anneal_for_sequencing",
                              "sequencing_polymerase", "bind_sequencing_polymerase",
                              "binding_cleanup_beads", "abc_loading_buffer", "binding_cleanup",
                              "allocate_binding_qc", "binding_qc", "revio_library"),abc_source)
    g.declare_reviewed_scope(("dna", "repair", "end_prep", "hairpins", "ligase",
                              "ligate", "cleanup_beads", "ligation_cleanup", "nuclease",
                              "remove_linear", "ampure", "size_select", "library"),
                             authority)
    return g.require_publishable()
