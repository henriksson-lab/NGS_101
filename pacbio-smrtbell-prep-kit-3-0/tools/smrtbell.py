"""Topology model for PacBio SMRTbell prep kit 3.0 libraries."""
from __future__ import annotations
from dataclasses import replace
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Construct, HairpinCapVisual, Scene, Segment, complement_segments, feature
from adapter_ligation import AdapterLigationGeometry
from dumbbell import Dumbbell, smrtbell_sequencing_plan
from endprep import dA_tailed_scene, repair_and_dA_tail
from protocol_graph import Disposition, Highlight, InputRole, MaterialKind, ProtocolGraph, StepKind, Terminal


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    return Segment(name=name, top=top, tag=tag, **kw)


INSERT = Construct([seg("genomic insert", "X" * 48, placeholder=True)],
                   name="genomic insert of unassigned exact length")
END_PREP = repair_and_dA_tail(INSERT)
INDEX_SOURCE = "https://www.pacb.com/wp-content/uploads/SMRTbell_adapter_indexes.fasta_.zip"
TRAINING_SOURCE = ("https://www.pacb.com/wp-content/uploads/Whole-genome-and-metagenome-"
                   "library-preparation-using-SMRTbell-prep-kit-3.0-training.pdf#page=24")
PLATE_STRUCTURE_SOURCE = (
    "https://web.archive.org/web/20240423100327id_/http://www.pacb.com/wp-content/uploads/"
    "SMRTbell-Express-TPK-2.0-Overview-Multiplexed-Microbial-Library-Prep-Customer-Training.pdf#page=14")
REVIO_SPRQ_SOURCE = "https://www.pacb.com/wp-content/uploads/Insert-Revio-SPRQ-polymerase-kit.pdf"
STANDARD_PRIMER_STOCK = "102-797-700"
PLATE_96A_BC2002 = Segment(
    "bc2002", "TGCATGTCAT", "cbc",
    feature=feature("smrtbell_adapter_index", "sample_index", "fixed",
                    note="Representative choice from SMRTbell adapter plate 96A."),
)
PAD = Segment("5-base adapter pad", "GAGTA")
ADAPTER_DT = Segment("Adapter dT", "T")
INSERT_DA = Segment("Insert dA", "A")
# The separate drawing of this exact plate prints C and G beside the 27-base loop.
LOOP = Segment("27-base 96A loop", "TTTTCCTCCTCCTCCGTTGTTGTTGTT")
PAIRED_ARM = (Segment("Loop-proximal paired G", "G"), PLATE_96A_BC2002, PAD)
RETURN_ARM = tuple(complement_segments(PAIRED_ARM))
CAP_PARTS = (*RETURN_ARM, LOOP, *PAIRED_ARM)
CAP_STEM = sum(len(part.top) for part in PAIRED_ARM)
# The opposing insert dA and hairpin dT are now paired. Their source identity is
# retained in the extended duplex rather than counting either base again in a cap.
CLOSED_DUPLEX = Construct([ADAPTER_DT, *INSERT, INSERT_DA], name="genomic duplex with paired A/T contacts")
CAP = "".join(part.top for part in CAP_PARTS)
SMRTBELL = Dumbbell(CLOSED_DUPLEX, CAP, CAP, name="Indexed SMRTbell library",
                    insert_overhang="", adapter_overhang="", left_stem_length=CAP_STEM,
                    right_stem_length=CAP_STEM)
END_PREP_TIMES = ((37, 30), (65, 5))
LIGATION = (20, 30)
NUCLEASE = (37, 15)
# Procedure 102-166-600 Rev09 steps 5.9-5.22: 95 uL (1X) SMRTbell cleanup beads after
# ligation; steps 7.1-7.14: 3.1X (155 uL) of 35% v/v AMPure PB after nuclease treatment.
POST_LIGATION_BEADS_UL = 95
SIZE_SELECTION_BEADS = (3.1, 35)
SEQUENCING_UNAVAILABLE = ("The two bc2002 caps are reconstructed from the mapped index arm and "
                          "the vendor’s same-plate loop drawing. The exact Standard primer footprint "
                          "and first copied base remain unresolved.")
LIGATION_EVIDENCE = ("PacBio 102-390-900 Rev03 p. 24 draws the 96A adapter with a duplex "
                     "10-base barcode, then a duplex 5-base pad and a 3′ dT overhang. The linked "
                     "index FASTA specifies the 16-base bc2002 arm; opposite paired bases follow "
                     "by reverse complementation. PacBio 101-742-600 Version 04 p. 14 gives the "
                     "loop and neighboring C/G pair of the identical 102-009-200 adapter plate. "
                     "Rev09 §§4–5 supplies the insert dA and ligation.")


def end_prep_scene():
    scene = dA_tailed_scene(END_PREP)
    scene.note("top", "Schematic insert width; ligation-ready 5′ phosphate inferred.")
    return scene


def polymerase_cycle() -> Construct:
    opposite = [replace(part, top=part.top.upper()) for part in complement_segments(CLOSED_DUPLEX.segments)]
    right_cap = [replace(part, name="Right " + part.name) for part in CAP_PARTS]
    left_cap = [replace(part, name="Left " + part.name) for part in CAP_PARTS]
    return Construct([*CLOSED_DUPLEX, *right_cap, *opposite, *left_cap],
                     name="one indexed SMRTbell template circuit")


FINAL_LIBRARY = polymerase_cycle()


def barcoded_terminal_view():
    view = Scene()
    view.strand("indexed arm", [*PAIRED_ARM, ADAPTER_DT], label="96A adapter 3′ arm", mod5="…")
    view.anneal("paired arm", RETURN_ARM, to="indexed arm",
                pair=(RETURN_ARM[0].name, PAD.name), label="96A adapter 5′ arm", mod3="…")
    view.overhang("indexed arm", ADAPTER_DT.name, polarity="3-prime", owner="adapter", text="3′ dT")
    view.labels("indexed arm")
    return view


def closed_template_rows():
    rows = SMRTBELL.rows()
    # After ligation the paired overhang bases sit in the extended duplex.
    # The curved cap carries the remaining paired stem and unknown interior.
    for row in rows:
        if isinstance(row.visual, tuple):
            row.visual = tuple(replace(visual, label="bc2002 hairpin" if visual.side == "left" else "second hairpin",
                                       title=f"{visual.side} bc2002 hairpin with sealed dA/dT contact")
                               if isinstance(visual, HairpinCapVisual) else visual for visual in row.visual)
    return rows


def protocol_graph():
    authority = ('Commercial protocol: PacBio WGS/metagenome procedure '
                 '<a href="https://www.pacb.com/wp-content/uploads/Procedure-checklist-Preparing-whole-genome-and-metagenome-libraries-using-SMRTbell-prep-kit-3.0.pdf">102-166-600 Rev09</a>.')
    g = ProtocolGraph("PacBio SMRTbell prep kit 3.0", authority=authority)
    dna = g.input("dna", "Sheared human genomic DNA; guide recommends 15–20 kb", MaterialKind.MOLECULAR,
                  state=INSERT, primary=True)
    input_beads = g.input("sheared_dna_beads", "1X SMRTbell cleanup beads", MaterialKind.SELECTION)
    input_dna = g.product("cleaned_sheared_dna", "Purified sheared DNA", MaterialKind.MOLECULAR, state=dna.state)
    input_waste = g.product("shear_cleanup_waste", "Post-shearing supernatant and washes", MaterialKind.WASTE)
    g.react("clean_sheared_dna", "Clean up sheared DNA before repairing the ends", StepKind.CLEANUP,
            ((dna, InputRole.TEMPLATE), (input_beads, InputRole.SELECTION)), (input_dna, input_waste),
            changes_molecule=False, source=authority + " §3")
    g.discard(input_waste, "Discarded workup fractions after bead selection.")
    g.declare_reviewed_scope((input_beads.id, "clean_sheared_dna", input_dna.id), authority + " §3")
    repair = g.input("repair", "damage-repair, end-repair and dA-tailing enzymes",
                     MaterialKind.CATALYST)
    tailed = g.product("tailed", "repaired dA-tailed genomic inserts",
                       MaterialKind.MOLECULAR, state=end_prep_scene(), chemical_state=END_PREP)
    g.react("end_prep", "Repair DNA damage and ends, and dA-tail",
            StepKind.END_REPAIR,
            ((input_dna, InputRole.TEMPLATE), (repair, InputRole.CATALYST)), (tailed,))
    hairpins = g.input("hairpins", "Selected overhang hairpin adapter, plate 96A bc2002",
                       MaterialKind.ADAPTER, state=barcoded_terminal_view(), inferred=True,
                       source=LIGATION_EVIDENCE)
    ligase = g.input("ligase", "SMRTbell ligase", MaterialKind.CATALYST)
    closed = g.product("closed", "closed SMRTbell molecules", MaterialKind.MOLECULAR,
                       state=tuple(closed_template_rows()), chemical_state=SMRTBELL, inferred=True,
                       source=authority + " (indexed adapter option: " + INDEX_SOURCE + ")")
    g.react("ligate", "Ligate a plate 96A hairpin to each insert end", StepKind.LIGATION,
            ((tailed, InputRole.TEMPLATE), (hairpins, InputRole.STRUCTURAL),
             (ligase, InputRole.CATALYST)), (closed,), geometry=AdapterLigationGeometry.known(
                 "cohesive", tailed.state, hairpins.state, statement=LIGATION_EVIDENCE))
    beads1 = g.input("cleanup_beads", "1X SMRTbell cleanup beads (95 µL)",
                     MaterialKind.CONDITION)
    ligated = g.product("ligated", "bead-purified ligation products",
                        MaterialKind.MOLECULAR, state=closed.state, inferred=True,
                        source=authority + " (full base order reconstructed from the exact 96A figure and FASTA)")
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
                        source=authority + " (full base order reconstructed from the exact 96A figure and FASTA)")
    g.react("remove_linear", "Digest susceptible DNA in the ligation mixture", StepKind.DIGESTION,
            ((ligated, InputRole.TEMPLATE), (nuclease, InputRole.CATALYST),
             (nuclease_buffer, InputRole.CONDITION)),
            (treated,), source=authority + " Sections 6.7–6.8 and 7",
            reason="The treatment changes susceptible species. Nuclease and digestion products are carried to cleanup.")
    ampure = g.input("ampure", "3.1X (155 µL) 35% v/v AMPure PB beads",
                     MaterialKind.SELECTION, source=authority)
    library = g.product("library", "size-selected SMRTbell library",
                        MaterialKind.LIBRARY, state=closed.state, inferred=True,
                        source=authority + " (full base order reconstructed from the exact 96A figure and FASTA)")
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
    seq_primer = g.input("abc_primer", f"Standard sequencing primer {STANDARD_PRIMER_STOCK}", MaterialKind.OLIGO,
                         source=abc_source + "; Revio SPRQ polymerase kit insert 103-548-900 Rev02")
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
    measured = g.product("binding_concentration", "Measured post-binding concentration", MaterialKind.CONDITION)
    qc_result = g.product("assayed_qc", "Separate assayed Qubit aliquot", MaterialKind.QC)
    g.react("measure_binding_qc", "Measure the separate post-binding Qubit sample",
            StepKind.GENERIC, ((qc, InputRole.TEMPLATE), (assay, InputRole.CONDITION)),
            (qc_result, measured), changes_molecule=False, source=abc_source)
    g.mark_terminal(Terminal(qc_result.id, Disposition.QC, "Separate analytical aliquot."))
    calculator = g.input("loading_calculator", "SMRT Link Loading Calculator", MaterialKind.CONDITION)
    loaded = g.product("library_for_plate", "Diluted library for the sequencing reagent plate",
                       MaterialKind.LIBRARY, state=conditioned.state, chemical_state=SMRTBELL)
    g.react("prepare_plate_input", "Dilute the retained complex for sequencing", StepKind.GENERIC,
            ((conditioned, InputRole.TEMPLATE), (measured, InputRole.CONDITION),
             (calculator, InputRole.CONDITION)), (loaded,), changes_molecule=False, source=abc_source)
    g.declare_reviewed_scope(("binding_qubit", "measure_binding_qc", "loading_calculator",
                              "prepare_plate_input", "library_for_plate"), abc_source)
    g.annotate(Highlight(
        "measure_binding_qc", "Revio measurement and loading calculation",
        "Rev09 steps 8.23–8.24 specify a Qubit dsDNA HS analytical sample and "
        "use SMRT Link for the final dilution calculation. The guide excludes Qubit Flex "
        "for polymerase-bound library measurements in Loading buffer."))
    g.sequence(loaded, smrtbell_sequencing_plan(SMRTBELL, FINAL_LIBRARY, limitation=SEQUENCING_UNAVAILABLE))
    g.declare_reviewed_scope(("abc_primer", "abc_annealing_buffer", "anneal_for_sequencing",
                              "sequencing_polymerase", "bind_sequencing_polymerase",
                              "binding_cleanup_beads", "abc_loading_buffer", "binding_cleanup",
                              "allocate_binding_qc", "binding_qc", "revio_library"),abc_source)
    g.declare_reviewed_scope(("dna", "repair", "end_prep", "hairpins", "ligase",
                              "ligate", "cleanup_beads", "ligation_cleanup", "nuclease",
                              "remove_linear", "ampure", "size_select", "library"),
                             authority)
    return g.require_publishable()
