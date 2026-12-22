"""Telo-seq targeted Oxford Nanopore workflow (Schmidt et al. 2024).

Source choices (round 2026-10-17-breadth-first-20): Methods "Telo-seq library
preparation" (PMC11189484 JATS ``.xml.txt`` line 169) and Supplementary Table 7
(Supplementary Information ``MOESM1_ESM.pdf.txt`` lines 1780-1796).  The graph is
assembled here from those passages; only the neutral phase algebra
(``PhasedTelomereAdapter``) is imported from ``lib/telomere``.
"""
from __future__ import annotations
from copy import deepcopy
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
from chemdraw import Scene, Segment, complement_segments, oligo, revcomp
import nanopore_library as ont
from adapter_ligation import AdapterLigationGeometry
from protocol_graph import (AnnotationSlot, Highlight, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind)
from protocol_model import molecule, role
from telomere import PhasedTelomereAdapter, TelomereEnd
from restriction import ECORV

TITLE="Telo-seq"
SOURCE='Schmidt et al. 2024, <a href="https://doi.org/10.1038/s41467-024-48917-7">doi:10.1038/s41467-024-48917-7</a>.'
METHODS=SOURCE+" Methods, Telo-seq library preparation (PMC11189484 JATS line 169)."
TABLE7=SOURCE+" Supplementary Table 7 (Supplementary Information PDF lines 1780–1796)."
PEER_REVIEW_URL = (
    "https://media.springernature.com/original/springer-static/esm/"
    "art%3A10.1038%2Fs41467-024-48917-7/MediaObjects/41467_2024_48917_MOESM2_ESM.pdf"
)
HG002_TABLE_URL = (
    "https://media.springernature.com/original/springer-static/esm/"
    "art%3A10.1038%2Fs41467-024-48917-7/MediaObjects/41467_2024_48917_MOESM1_ESM.pdf#page=19"
)
HG002_ARCHIVE_METADATA_URL = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=30532145,30532144&retmode=xml"
)
FLOW_CELL_SOURCE = METHODS + "; author response in published Peer Review File p. 23."

AMII_COMPARATOR = "Oxford Nanopore WO 2023/222657, Example 1, Figure 3 and SEQ ID NO: 24"
RECOVERY_EVIDENCE = (AMII_COMPARATOR + "; ONT NBE_9065_v109 revAP, §6; "
                     "Schmidt et al. Methods, kit workflow begins at AMII ligation.")

CORE="AGCAATACGTAACTGAACGAAGT"
# Supplementary Table 7 prints these six /5Phos/ telorettes as T1, T2, T3, T3, T5, T6.
TELORETTES=(
"AGCAATACGTAACTGAACGAAGTCCCTAACCCTAACCCTAA",
"AGCAATACGTAACTGAACGAAGTTAACCCTAACCCTAACCC",
"AGCAATACGTAACTGAACGAAGTCTAACCCTAACCCTAACC",
"AGCAATACGTAACTGAACGAAGTCCTAACCCTAACCCTAAC",
"AGCAATACGTAACTGAACGAAGTAACCCTAACCCTAACCCT",
"AGCAATACGTAACTGAACGAAGTACCCTAACCCTAACCCTA")
PRINTED_LABELS=("T1","T2","T3","T3","T5","T6")
S1="ACTTCGTTCAGTTACGTATTGCTAGCAAT"
ADAPTER=PhasedTelomereAdapter(CORE)
REPRESENTATIVE_END=TelomereEnd(overhang_copies=ADAPTER.arm_copies)
# The S1 prefix pairs to the telorette core. Fig. 1A shows the remaining
# 3′ extension as the cohesive contact with the motor adapter.
S1_CORE_PAIRING=S1[:len(CORE)]==revcomp(CORE)
S1_EXTENSION=S1[len(CORE):]
AMII_TIP=revcomp(S1_EXTENSION)
# INFERRED AMII duplex arm (ref/concepts/ont_adapter_disclosure.md): every ONT adapter top
# strand printed or templated so far (Dorado LSK109/LSK110, class b; CHTD NA, class a)
# continues ACTTCGTTCAGTTACGT before ATTGCT, and the NA bottom strand pairs exactly that
# 17-nt stem, leaving the 6-nt ATTGCT cohesive end (class d).  The 5' start (AATGT in R9
# kits, CCTGT from LSK110 on) is not assigned for SQK-NBD111; the motor, leader and the
# partner strand's 3' continuation are not published (class e).
AMII_STEM=ont.ADAPTER_ARM[:-len(AMII_TIP)+1]
if AMII_STEM+AMII_TIP!=ont.LA_TOP[5:] or revcomp(AMII_STEM)!=ont.NATIVE_ADAPTER_BOTTOM[:17]:
    raise AssertionError("AMII stem and tip no longer match the ONT adapter top strand")
AMII_BODY_LABEL="[motor + leader; AATGT or CCTGT start unassigned for NBD111; ONT does not publish them]"
# Figure 1a places the dA at the C-rich strand's distal 3′ end.
DISTAL_ECORV_C=ECORV.site[:ECORV.top_cut]
DISTAL_ECORV_G=revcomp(DISTAL_ECORV_C)

DISCREPANCY=("Source discrepancy: Schmidt et al. Methods (JATS line 169) specify six phased "
    "telorette adapters, but Supplementary Table 7 (Supplementary Information PDF lines "
    "1780–1796) labels both the third and fourth distinct sequences T3 and has no T4 row. "
    "The model retains all six printed sequences in table order, treating the fourth "
    "sequence as the fourth phase; the intended fourth label has not been confirmed by the authors.")


def oligos():
    rows=[oligo(f"{label} (printed; row {i})",(Segment("telorette core",CORE),Segment("telomere-complement arm",seq[len(CORE):])),mods="/5Phos/")
          for i,(label,seq) in enumerate(zip(PRINTED_LABELS,TELORETTES),1)]
    rows.append(oligo("S1 splint",(Segment("telorette-core complement",S1[:len(CORE)]),Segment("3′ extension",S1_EXTENSION))))
    return tuple(rows)


def _s1_annealed_end(chromosome, splint):
    """Anneal the supplied S1 to the retained telorette core (Table 7)."""
    scene = deepcopy(chromosome)
    core = scene.strands["tagged C-rich strand"].segs[0]
    paired_s1 = Segment("S1 core complement", splint[:len(core.top)], "r2")
    s1_extension = Segment("S1 3′ extension", splint[len(core.top):], "r2")
    scene.anneal("S1", (paired_s1, s1_extension), to="tagged C-rich strand",
                 pair=(paired_s1.name, core.name), mod3="OH")
    return scene


def _telorette_geometry():
    scene = ADAPTER.annealed_scene(REPRESENTATIVE_END)
    return AdapterLigationGeometry.known(
        "splinted", scene,
        statement="A compatible printed telorette is shown on one representative native G-overhang phase. "
                  "Its 3′ end abuts the native C-rich strand at the nick. The sample phase and overhang length vary.")


def _ligated_telorette_end(geometry, *, distal=None):
    precursor = geometry.scenes[0]
    adapter = precursor.strands["terminal adapter"].segs
    chromosome = precursor.strands["C-rich strand"].segs
    g_rich = precursor.strands["G-rich strand"].segs
    c_rich = (*adapter, *chromosome)
    if distal is not None:
        g_rich = (Segment("EcoRV 5′ half-site", DISTAL_ECORV_G), *g_rich)
        c_rich += (Segment("EcoRV 3′ half-site", DISTAL_ECORV_C),)
        if distal == "tailed":
            c_rich += (Segment("3′ dA tail", "A"),)
    scene = Scene()
    scene.strand("G-rich strand", g_rich, mod5="P" if distal else "")
    scene.anneal("tagged C-rich strand", c_rich, to="G-rich strand",
                 pair=("duplex telomere'", "duplex telomere"), unpaired=(adapter[0].name,),
                 mod5="P", mod3="OH" if distal else "")
    scene.junction("tagged C-rich strand", adapter[-1].name, chromosome[0].name,
                   "sealed telorette-to-chromosome nick")
    return scene


def _amii_stock():
    return molecule("AMII strand with inferred cohesive tip", (
        role("AMII motor, leader and 5′ start; not published by ONT"),
        Segment("inferred AMII duplex arm", AMII_STEM, inferred=True),
        Segment("inferred AMII 3′ cohesive tip", AMII_TIP, inferred=True),
    ))


def _amii_contact_and_product(precursor):
    """Source Fig. 1A geometry with symbolic distal motor domains."""
    ready = deepcopy(precursor)
    tagged = ready.strands["tagged C-rich strand"].segs
    core, telorette_arm, native = tagged[:3]
    splint_core, splint_extension = ready.strands["S1"].segs
    stem = Segment("inferred AMII duplex arm", AMII_STEM, inferred=True)
    opposite_stem = Segment("inferred AMII partner arm", revcomp(AMII_STEM), inferred=True)
    motor_arm = Segment("AMII 5′ start, leader and motor (ONT does not publish)", "XXXXXX", placeholder=True)
    opposite_arm = Segment("AMII partner 3′ continuation (ONT does not publish)", "XXXXXX", placeholder=True)
    amii_tip = Segment("inferred AMII 3′ cohesive tip", AMII_TIP, inferred=True)
    ready.anneal("AMII ligating strand", (motor_arm, stem, amii_tip), to="S1", above=True,
                 pair=(amii_tip.name, splint_extension.name), mod3="OH")
    ready.anneal("AMII opposing strand", (opposite_stem, opposite_arm), to="AMII ligating strand",
                 pair=(opposite_stem.name, stem.name), unpaired=(opposite_arm.name,), mod5="P")
    motor_end = ready.overhang("AMII ligating strand", amii_tip.name, polarity="3-prime")
    splint_end = ready.overhang("S1", splint_extension.name, polarity="3-prime", owner="substrate")

    product = Scene()
    # The sequenced strand is drawn from the inferred 17-nt AMII arm; the unpublished
    # start, leader and motor stay in its 5' label.
    product.strand("motor-adapted chromosome", (stem, amii_tip, *tagged),
                   label="C-rich strand from the inferred AMII arm",
                   mod5=AMII_BODY_LABEL,
                   mod3=ready.strands["tagged C-rich strand"].mod3, sequencing_template=True)
    g_rich = ready.strands["G-rich strand"]
    product.anneal("G-rich strand", g_rich.segs, to="motor-adapted chromosome",
                   pair=("duplex telomere", "duplex telomere'"), mod5=g_rich.mod5)
    product.anneal("joined splint strand", (splint_core, splint_extension, opposite_stem, opposite_arm),
                   to="motor-adapted chromosome", pair=(splint_core.name, core.name),
                   unpaired=(opposite_arm.name,))
    product.junction("motor-adapted chromosome", amii_tip.name, core.name,
                     "sealed AMII–telorette junction")
    product.junction("motor-adapted chromosome", telorette_arm.name, native.name,
                     "Previously sealed telorette–chromosome bond")
    product.junction("joined splint strand", splint_extension.name, opposite_stem.name,
                     "sealed S1–AMII junction")
    geometry = AdapterLigationGeometry.known(
        "cohesive", ready, contact_pairs=((motor_end, splint_end),), statement=
        "Figure 1A depicts the S1 extension paired to the AMII cohesive end. The local AMII "
        "tip is inferred as the reverse complement of the printed S1 extension. The 17-nt AMII arm "
        "before it is the stretch shared by ONT\'s Dorado LSK109/LSK110 templates and the printed "
        "Native Adapter strands (CHTD rev AV section 15), inferred for AMII. "
        "The linked Oxford Nanopore patent shows ATTGCT immediately before the telorette in its "
        "AMII-H example, and the historical EXP-NBD104/114 guide shows the same recipient tip as S1. "
        "ONT does not publish the AMII 5′ start for this kit generation, its leader, motor, partner-strand "
        "continuation or the ligation-mix formulation.")
    return geometry, product


def _cleanup(g, substrate, ident, label, beads_label, kept_label):
    beads=g.input(ident+"_beads", beads_label, MaterialKind.SELECTION, source=METHODS)
    kept=g.product(ident+"_eluate", kept_label, MaterialKind.MOLECULAR, state=substrate.state, source=METHODS)
    waste=g.product(ident+"_waste", "AMPure XP supernatant and washes", MaterialKind.WASTE, source=METHODS)
    g.react(ident, label, StepKind.CLEANUP, ((substrate,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),
            (kept,waste), source=METHODS, changes_molecule=False)
    g.discard(waste, "removed with the bead supernatant and washes")
    return kept


def _heat_inactivate(g, substrate, enzyme, label, condition):
    key = f"inactivate_{enzyme}"
    heat = g.input(key + "_heat", condition, MaterialKind.CONDITION, source=METHODS)
    treated = g.product(key + "_product", label, MaterialKind.MOLECULAR,
                        state=substrate.state, source=METHODS)
    g.react(key, label, StepKind.THERMAL_TREATMENT,
            ((substrate, InputRole.TEMPLATE), (heat, InputRole.CONDITION)),
            (treated,), changes_molecule=False, source=METHODS)
    return treated


def protocol_graph() -> ProtocolGraph:
    g=ProtocolGraph(TITLE, authority=METHODS)
    gdna=g.input("genomic_dna","15 µg extracted genomic DNA with native telomeres",MaterialKind.BIOLOGICAL,
                 state=REPRESENTATIVE_END.scene(),primary=True)
    telorettes=g.input("telorettes","six /5Phos/ phased telorettes (Supplementary Table 7), pre-mixed equally to 1 µM; 20 µL",
                       MaterialKind.OLIGO, state=TELORETTES, source=TABLE7)
    ligase=g.input("t4_ligase","10,000 U T4 DNA ligase (NEB M0202)",MaterialKind.CATALYST)
    ligation_buffer=g.input("telorette_ligation_buffer","1× rCutSmart with 0.4 mM ATP in the 200 µL reaction",
                           MaterialKind.CONDITION, source=METHODS)
    telorette_geometry = _telorette_geometry()
    tagged=g.product("telorette_ligated","telorette ligated to the native C-rich strand at the G-overhang",
                     MaterialKind.MOLECULAR,state=_ligated_telorette_end(telorette_geometry))
    g.react("ligate_telorettes","Anneal telorettes to the G-overhang and ligate to the C-strand (35 °C 16 h)",StepKind.LIGATION,
            ((gdna,InputRole.TEMPLATE),(telorettes,InputRole.STRUCTURAL),(ligase,InputRole.CATALYST),
             (ligation_buffer,InputRole.CONDITION)),(tagged,),
            geometry=telorette_geometry)
    tagged = _heat_inactivate(g, tagged, "t4_ligase", "Heat-inactivate T4 DNA ligase before EcoRV digestion",
                              "65 °C for 10 min")
    ecorv=g.input("ecorv","80 U EcoRV-HF (NEB R3195)",MaterialKind.CATALYST)
    cut_state = _ligated_telorette_end(telorette_geometry, distal="blunt")
    cut=g.product("ecorv_cut","telorette-tagged DNA with distal blunt EcoRV ends",MaterialKind.MOLECULAR,state=cut_state)
    g.react("digest_ecorv","Cut genomic DNA with EcoRV-HF (37 °C for 30 min)",StepKind.DIGESTION,
            ((tagged,InputRole.TEMPLATE),(ecorv,InputRole.CATALYST)),(cut,))
    inactivated = _heat_inactivate(g, cut, "ecorv", "Heat-inactivate EcoRV-HF before dA-tailing",
                                    "65 °C for 20 min")
    klenow=g.input("klenow","45 U Klenow Fragment (3′→5′ exo−) (NEB E6053)",MaterialKind.CATALYST)
    tail_buffer=g.input("tail_buffer","1× NEBNext dA-tailing reaction buffer",
                        MaterialKind.CONDITION, source=METHODS)
    tailed_state = _ligated_telorette_end(telorette_geometry, distal="tailed")
    tailed=g.product("distal_tailed","EcoRV-cut ends with a 3′ dA overhang (reduces concatemer ligation)",MaterialKind.MOLECULAR,state=tailed_state)
    g.react("tail_distal","dA-tail the blunt EcoRV ends in five 50 µL aliquots (37 °C 30 min)",StepKind.TAILING,
            ((inactivated,InputRole.TEMPLATE),(klenow,InputRole.CATALYST),
             (tail_buffer,InputRole.CONDITION)),(tailed,))
    clean1=_cleanup(g,tailed,"ampure_1x","Purify with 1x AMPure XP; elute in 190 µL water (37 °C 15 min)",
                    "1x v/v AMPure XP (Beckman Coulter A63881)","purified dA-tailed telorette-tagged DNA")
    s1=g.input("s1_splint","S1 splint oligo (Supplementary Table 7), 100 nM",MaterialKind.OLIGO,state=S1,source=TABLE7)
    salt=g.input("splint_salt","50 mM NaCl for splint annealing",MaterialKind.CONDITION, source=METHODS)
    annealed=g.product("s1_annealed","S1 annealed to the telorette core",MaterialKind.MOLECULAR,state=_s1_annealed_end(clean1.state, s1.state),source=TABLE7)
    g.react("anneal_s1","Anneal the S1 splint (50 °C 1 h)",StepKind.HYBRIDIZATION,
            ((clean1,InputRole.TEMPLATE),(s1,InputRole.STRUCTURAL),(salt,InputRole.CONDITION)),(annealed,))
    clean2=_cleanup(g,annealed,"ampure_05x","Purify with 0.5x AMPure XP; elute in 30 µL water (37 °C 15 min)",
                    "0.5x v/v AMPure XP","S1-annealed telorette-tagged DNA")
    motor=g.input("motor_adapter","AMII motor-loaded sequencing adapter (SQK-NBD111 kit instructions)",MaterialKind.ADAPTER,state=_amii_stock(),inferred=True,
                  source=METHODS + " " + AMII_COMPARATOR + " corroborates the local six-base tip only.")
    kit_ligase=g.input("motor_ligase","SQK-NBD111 sequencing-adapter ligation reagents",MaterialKind.CATALYST,inferred=True,
                       source=METHODS+" Reagent identity follows the kit instructions, which were not inspected.")
    motor_geometry, motor_product = _amii_contact_and_product(clean2.state)
    library=g.product("library","Telo-seq nanopore library",MaterialKind.LIBRARY,state=motor_product)
    g.react("ligate_motor","INFERRED contact bases — ligate AMII via the S1 splint",StepKind.LIGATION,
            ((clean2,InputRole.TEMPLATE),(motor,InputRole.STRUCTURAL),(kit_ligase,InputRole.CATALYST)),(library,),
            geometry=motor_geometry, source=METHODS + " Figure 1A and Supplementary Table 7.")
    recovery_beads = g.input("motor_recovery_beads", "AMPure XP post-ligation recovery",
                             MaterialKind.SELECTION, inferred=True, source=RECOVERY_EVIDENCE)
    recovered = g.product("recovered_library", "Recovered motor-adapted telomere DNA",
                          MaterialKind.LIBRARY, state=library.state, inferred=True, source=RECOVERY_EVIDENCE)
    recovery_waste = g.product("motor_recovery_waste", "Separated bead cleanup fractions", MaterialKind.WASTE)
    g.react("recover_motor_library", "INFERRED — retain motor-adapted DNA on beads and recover the eluate",
            StepKind.CLEANUP, ((library, InputRole.TEMPLATE), (recovery_beads, InputRole.SELECTION)),
            (recovered, recovery_waste), changes_molecule=False, source=RECOVERY_EVIDENCE)
    g.discard(recovery_waste, "Removed during recovery. The study's wash and elution recipe remains open.")
    flow_cell = g.input("gridion_flow_cell", "MinION-format R9.4.1 flow cell on GridION", MaterialKind.CONDITION,
                        source=FLOW_CELL_SOURCE)
    loaded = g.product("loaded_library", "Telo-seq library on its assigned flow cell",
                       MaterialKind.LIBRARY, state=recovered.state)
    g.react("load_library", "Load the library on its dedicated flow cell", StepKind.GENERIC,
            ((recovered, InputRole.TEMPLATE), (flow_cell, InputRole.CONDITION)), (loaded,),
            changes_molecule=False, source=FLOW_CELL_SOURCE)
    g.sequence(loaded,SequencingPlan(
        acquired_roles=("Nanopore strand",),
        read_uses={"Nanopore strand": "Basecall with the Bonito telomere model and identify telomeric reads with NCRF"},
        limitation="GridION with one MinION-format R9.4.1 flow cell per library. "
                   "Read length varies by molecule. The motor controls pore entry."))
    g.annotate(Highlight(
        loaded.id, "Telomere length is a downstream measurement",
        "Bonito basecalling yields strand reads. NCRF and the terminal-repeat and adjacent-subtelomere "
        "filters select reads for length measurement. The length analysis can combine repeat segments "
        "from the same read across allowed gaps into one reported measurement.",
        AnnotationSlot.SEQUENCING,
    ))
    inferred_recovery = (recovery_beads.id, recovered.id, "recover_motor_library")
    verified_loading = (flow_cell.id, "load_library")
    g.declare_reviewed_scope(tuple(key for key in (*g.materials, *g.steps)
                                   if key not in inferred_recovery + verified_loading), METHODS)
    g.declare_reviewed_scope(inferred_recovery, RECOVERY_EVIDENCE)
    g.declare_reviewed_scope(verified_loading, FLOW_CELL_SOURCE)
    return g.require_publishable()


def panels():
    telorette = _telorette_geometry()
    motor = protocol_graph().steps["ligate_motor"].geometry
    return [
        ("Representative annealed telorette", telorette.rows(), telorette.statement),
        ("Inferred S1–AMII cohesive contact", motor.rows(), motor.statement),
    ]
