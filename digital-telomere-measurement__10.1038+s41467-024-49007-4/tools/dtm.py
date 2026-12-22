"""Digital Telomere Measurement workflow (Sanchez et al. 2024)."""
from __future__ import annotations
import sys
from copy import deepcopy
from dataclasses import dataclass
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
import nanopore_library as ont
from chemdraw import Row, Scene, Segment, complement_segments, feature, oligo, revcomp
from adapter_ligation import AdapterLigationGeometry
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind, Terminal
from telomere import TelomereEnd

SEQ_TETHER="AACCTTGGAGATGCACGGAGCAAGCAAT"
CAPTURE="TGCTCCGTGCATCTCCAAGGTTCACAAAGACACCGACAACTTTCTTCCTAACC"
# Supplementary Data 3 prints the oligos unpartitioned.  The partition is derived
# within that table: all eight canonical capture oligos share their first 22 nt
# (the seqTether-complementary arm) and last 7 nt (CCTAACC); the seven TSQ variants
# share the first 46 nt with p-t3-nb01 and differ only in the last 7 nt.  So the
# barcode is 24 nt and the telomere-targeting arm 7 nt.
CAPTURE_TETHER_ARM=CAPTURE[:22]
CAPTURE_BARCODE=CAPTURE[22:46]
CAPTURE_TELOMERE_ARM=CAPTURE[46:]

def oligos():
    return (
        oligo("seqTether",(Segment("seqTether",SEQ_TETHER),)),
        oligo("p-t3-nb01 capture oligo",(
            Segment("seqTether-complementary arm",CAPTURE_TETHER_ARM),
            Segment("capture barcode",CAPTURE_BARCODE,"cbc", feature=feature("capture_sample", "sample_index", "whitelist", whitelist="Sanchez 2024 Supplementary Data 3")),
            Segment("telomere arm",CAPTURE_TELOMERE_ARM)),mods="/5Phos/"),
    )

def _duplex():
    sc=Scene()
    sc.strand("capture",[Segment("seqTether-complementary arm",CAPTURE_TETHER_ARM),
                          Segment("capture barcode",CAPTURE_BARCODE,"cbc", feature=feature("capture_sample", "sample_index", "whitelist", whitelist="Sanchez 2024 Supplementary Data 3")),
                          Segment("telomere arm",CAPTURE_TELOMERE_ARM)],
              label="p-t3-nb01 capture",mod5="p")
    sc.anneal("tether",[Segment("paired seqTether",SEQ_TETHER[:22]),
                         Segment("seqTether 3-prime tail",SEQ_TETHER[22:])],
              to="capture",pair=("paired seqTether","seqTether-complementary arm"),
              unpaired=("seqTether 3-prime tail",),label="seqTether")
    sc.mark("capture","capture barcode",f"{len(CAPTURE_BARCODE)}-nt capture barcode (variable region of Supplementary Data 3)")
    return sc

def _telomere_capture(*, chromosome=None, capture_duplex=None, fill_gap=False):
    sc = deepcopy(chromosome) if chromosome is not None else TelomereEnd().scene()
    duplex = capture_duplex if capture_duplex is not None else _duplex()
    donor = duplex.strands["capture"]
    tether_arm, barcode, telomere_arm = donor.segs
    capture_parts = [tether_arm, barcode, telomere_arm]
    overhang = sc.strands["G-rich strand"].segs[-1]
    shift = 4
    if fill_gap:
        capture_parts.append(Segment("Conditional Pol IV fill", revcomp(overhang.top[:shift]),
                                     inferred=True))
    sc.anneal("capture oligo", capture_parts, to="G-rich strand",
              pair=(telomere_arm.name, overhang.name), shift=shift,
              unpaired=(tether_arm.name, barcode.name),
              label="Capture oligo with inferred extension" if fill_gap else "Capture oligo",
              mod5=donor.mod5, mod3="OH")
    tether = duplex.strands["tether"]
    sc.anneal("seqTether", tether.segs,
              to="capture oligo", pair=(tether.segs[0].name, tether_arm.name),
              unpaired=(tether.segs[1].name,), label="seqTether")
    sc.mark("capture oligo", telomere_arm.name,
            "Source capture arm positioned in a representative telomere register")
    capture_start, _ = sc.strands["capture oligo"].span(capture_parts[-1].name)
    _, chromosome_end = sc.strands["C-rich strand"].span("duplex telomere'")
    gap = capture_start - chromosome_end
    if gap != (0 if fill_gap else shift):
        raise ValueError("Capture extension geometry must reach the native C-rich boundary exactly")
    if fill_gap:
        sc.mark("capture oligo", capture_parts[-1].name, "Inferred fill from capture 3′ OH")
        sc.footer("Selected completed extension ends adjacent to the native C-rich 5′ end. "
                  "Their covalent connection remains unresolved.", "C-rich strand")
    else:
        sc.footer(f"The distal capture 5′ phosphate lies beside seqTether. {gap} drawn template "
                  "bases separate the capture 3′ OH from the native C-rich 5′ end. "
                  "The native 5′ modification and ligated bond remain unresolved.", "C-rich strand")
    return sc


def _amii_reference():
    """Local R9 adapter contact inferred from the independently drawn AMII geometry."""
    guide_arm = Segment("capture arm paired to seqTether", CAPTURE_TETHER_ARM)
    tether_core = Segment("paired seqTether", SEQ_TETHER[:len(CAPTURE_TETHER_ARM)])
    tether_tip = Segment("seqTether 3′ extension", SEQ_TETHER[len(CAPTURE_TETHER_ARM):])
    motor_tip = Segment("candidate AMII 3′ tip", revcomp(tether_tip.top), inferred=True)
    # INFERRED AMII stem (ref/concepts/ont_adapter_disclosure.md): the 17 nt before ATTGCT
    # in every ONT adapter top strand (Dorado LSK109/LSK110, class b; CHTD NA, class a), and
    # its partner by analogy with the printed Native Adapter bottom strand (class d).  The
    # AMII start, leader, motor and partner continuation are not published (class e).
    stem = Segment("inferred AMII duplex stem", ont.NA_STEM, inferred=True,
                   note="ONT adapter top-strand stem; ref/concepts/ont_adapter_disclosure.md")
    paired_stem = Segment("inferred AMII partner stem", revcomp(ont.NA_STEM), inferred=True,
                          note="By analogy with the printed Native Adapter bottom strand")
    if motor_tip.top != ont.NA_COHESIVE_END:
        raise AssertionError("candidate AMII tip no longer matches the ONT ATTGCT cohesive end")

    ready = Scene()
    ready.strand("capture", (guide_arm,), mod5="P", label="Local capture arm")
    ready.anneal("seqTether", (tether_core, tether_tip), to="capture",
                 pair=(tether_core.name, guide_arm.name), mod3="OH")
    ready.anneal("AMII ligating strand", (stem, motor_tip), to="seqTether",
                 pair=(motor_tip.name, tether_tip.name), above=True, mod3="OH",
                 mod5=ont.MOTOR_NOT_PUBLISHED)
    ready.anneal("AMII opposing strand", (paired_stem,), to="AMII ligating strand",
                 pair=(paired_stem.name, stem.name), mod5="P")
    ready.ligation_end("seqTether", tether_tip.name, kind="cohesive", polarity="3-prime", owner="substrate")
    ready.ligation_end("AMII ligating strand", motor_tip.name, kind="cohesive", polarity="3-prime")

    joined = Scene()
    joined.strand("capture with AMII", (stem, motor_tip, guide_arm), mod5=ont.MOTOR_NOT_PUBLISHED)
    joined.anneal("seqTether with AMII", (tether_core, tether_tip, paired_stem),
                  to="capture with AMII", pair=(tether_core.name, guide_arm.name))
    joined.junction("capture with AMII", motor_tip.name, guide_arm.name,
                    "candidate sealed AMII–capture junction")
    joined.junction("seqTether with AMII", tether_tip.name, paired_stem.name,
                    "candidate sealed seqTether–AMII junction")
    return ready, joined


def panels():
    amii_ready, amii_joined = _amii_reference()
    return [
        ("Anneal each barcoded capture oligo to seqTether",_duplex(),
         "The representative p-t3-nb01 sequence and seqTether are printed in Supplementary Data 3. The 22-nt tether-complementary arm, 24-nt barcode and 7-nt CCTAACC telomere arm are derived by comparing the printed canonical and variant capture oligos."),
        ("Anneal and ligate the capture duplex at native telomeres",_telomere_capture(),
         "CCTAACC is shown in a representative register on the terminal G-rich overhang. Its local gap is computed from the paired columns; sample-specific register and gap length remain unresolved. The Methods ligate the duplex overnight with T4 DNA ligase at 37 °C and heat-inactivate at 65 °C, but do not identify the sealed junction."),
        ("INFERRED — fill a representative capture–telomere gap", _telomere_capture(fill_gap=True),
         "The selected copy extends the capture 3′ hydroxyl across the drawn gap using the G-rich "
         "strand as template. The printed Methods specify Pol IV after ligase heat inactivation. "
         "The sample-specific tract, native end modification and covalent closure remain unresolved."),
        ("INFERRED — candidate R9 AMII contact", amii_ready,
         "The printed seqTether extension matches the S1 cohesive end drawn with AMII "
         "in the independent Telo-seq Figure 1a. The candidate AMII tip is its reverse complement, "
         "the ATTGCT cohesive end of ONT native-barcoding adapters. The 17-base stem before it is the "
         "stretch shared by ONT's Dorado adapter templates and the printed Native Adapter strands, "
         "inferred for AMII; ONT does not publish the AMII start, leader or motor."),
        ("INFERRED — locally sealed R9 AMII reference", amii_joined,
         "The reference preserves both local junctions. The native chromosome–capture junction, "
         "AMII start, leader and motor, and the R10 NA used with this kit, remain unresolved."),
    ]

TITLE = "Digital Telomere Measurement (DTM)"
SOURCE = 'Sanchez et al. 2024, <a href="https://doi.org/10.1038/s41467-024-49007-4">doi:10.1038/s41467-024-49007-4</a>.'
METHODS = "Sanchez et al. 2024 PMC11189511, Methods: Telomere capture sequencing nanopore library preparation (lines 158–160)"
TABLE = "Sanchez et al. 2024 Supplementary Data 3, MOESM6, rows seqTether and p-t3-nb01"


def _single(name, sequence, *, phosphate=False):
    sc = Scene()
    parts = ([Segment("seqTether-complementary arm", CAPTURE_TETHER_ARM),
              Segment("capture barcode", CAPTURE_BARCODE, "cbc",
                      feature=feature("capture_sample", "sample_index", "whitelist",
                                      whitelist="Sanchez 2024 Supplementary Data 3")),
              Segment("telomere arm", CAPTURE_TELOMERE_ARM)]
             if name == "p-t3-nb01" else [Segment(name, sequence)])
    sc.strand(name, parts, mod5="p" if phosphate else "")
    return sc


@dataclass(frozen=True)
class CapturedPopulation:
    """An unresolved assembly with unplaced identities and independent residues.

    Unplaced segments are metadata, not extra free strands or an invented bond.
    Residual scenes are possible co-resident physical classes, not observed yields.
    """
    assembly: Scene
    unplaced_segments: tuple[Segment, ...]
    possible_residuals: tuple[Scene, ...]

    def rows(self):
        rows = self.assembly.rows()
        for residual in self.possible_residuals:
            rows.extend([Row(), *residual.rows()])
        return rows


def _possible_residual(name, *, capture=False):
    sc = Scene()
    if capture:
        parts = [Segment("possible free capture tether arm", CAPTURE_TETHER_ARM, inferred=True),
            Segment("possible free capture barcode", CAPTURE_BARCODE, "cbc", inferred=True,
                feature=feature("capture_sample", "sample_index", "whitelist", whitelist="Sanchez 2024 Supplementary Data 3")),
            Segment("possible free capture telomere arm", CAPTURE_TELOMERE_ARM, inferred=True)]
    else:
        parts = [Segment(name, "[" + name + "]", placeholder=True, inferred=True)]
    sc.strand(name, parts, label="INFERRED — possible " + name, mod5="p" if capture else "")
    sc.footer("Candidate residual class only; abundance and cleanup carryover are unassigned, not claimed absent or fully removed.", name)
    return sc


def _product_state(label, chromosome: Scene, *, gap_filled=False, motor=False, barcode=None):
    """Keep unassigned covalent structure, retained identity and mixture scope."""
    sc = Scene()
    sc.strand("G-rich strand", chromosome.strands["G-rich strand"].segs, label=label)
    sc.anneal("C-rich strand", chromosome.strands["C-rich strand"].segs,
              to="G-rich strand", pair=("duplex telomere'", "duplex telomere"),
              label="Representative native telomere duplex interval")
    sc.footer("The native duplex interval is retained. Capture/tether placement after "
              "ligation and the covalent connection to the chromosome remain unresolved.", "G-rich strand")
    # Preserve the complete printed capture oligo and its local tether duplex
    # while leaving its post-ligation placement on the chromosome open.
    if "seqTether" in chromosome.strands:
        tether_parts = chromosome.strands["seqTether"].segs
        capture_strand = ("capture oligo" if "capture oligo" in chromosome.strands
                          else "capture arm window")
        capture_parts = chromosome.strands[capture_strand].segs
        arm = capture_parts[0]
        sc.strand("capture arm window", capture_parts, mod5="p",
                  label="INFERRED — retained capture oligo")
        sc.blank("capture arm window")
        sc.anneal("seqTether", tether_parts, to="capture arm window",
                  pair=(tether_parts[0].name, arm.name),
                  unpaired=(tether_parts[-1].name,), label="seqTether")
        if not motor:
            sc.ligation_end("seqTether", tether_parts[-1].name, kind="cohesive",
                            polarity="3-prime", owner="substrate",
                            text="Candidate recipient end in the retained tether class")
        sc.note("capture arm window", "The sample barcode remains in the capture oligo. "
                "The oligo's placement and covalent connection to the chromosome remain unresolved.")
    if barcode is None:
        barcode = Segment("retained capture barcode (position unassigned)", CAPTURE_BARCODE, "cbc",
            feature=feature("capture_sample", "sample_index", "whitelist", whitelist="Sanchez 2024 Supplementary Data 3"))
    if gap_filled:
        sc.footer("Pol IV fills potential gaps; tract length and participating strand remain unassigned in this model.", "G-rich strand")
    if motor:
        sc.footer("The selected R9 preparation uses the named AMII stock. Historical motor assembly and the sealed adapter boundary remain unresolved.", "G-rich strand")
    residuals = [
        _possible_residual("unreacted native genomic DNA"),
        _possible_residual("partially capture-adapted genomic DNA"),
        _possible_residual("free capture oligo", capture=True),
        _possible_residual("free or incompletely incorporated seqTether"),
    ]
    if motor:
        residuals.extend((_possible_residual("captured DNA without motor adapter"),
            _possible_residual("free or incompletely attached motor adapter")))
    return CapturedPopulation(sc, (barcode,), tuple(residuals))


def _cleanup(g, current, ident, ratio, label):
    beads = g.input(ident + "_beads", f"Promega ProNex beads ({ratio})",
                    MaterialKind.SELECTION, source=METHODS)
    pellet = g.product(ident + "_pellet", "Magnet-retained and washed ProNex pellet",
                       MaterialKind.MOLECULAR, state=current.state, inferred=current.inferred,
                       source=METHODS)
    waste = g.product(ident + "_waste", "Initial supernatant and two ethanol wash fractions",
                      MaterialKind.WASTE, source=METHODS)
    g.react(ident, f"Bind DNA to ProNex beads at {ratio}; retain, wash and dry the pellet",
            StepKind.CLEANUP, ((current, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
            (pellet, waste), source=METHODS, changes_molecule=False)
    g.discard(waste, "Removed on the magnet; class-specific recovery remains unresolved.")
    buffer = g.input(ident + "_buffer", "ONT elution buffer", MaterialKind.CONDITION,
                     source=METHODS)
    kept = g.product(ident + "_eluate", label, current.kind, state=current.state,
                     inferred=current.inferred, source=METHODS)
    spent = g.product(ident + "_spent_beads", "Residual magnetic beads after elution",
                      MaterialKind.WASTE, source=METHODS)
    g.react(ident + "_elute", "Elute DNA from the recovered beads in ONT EB (37 °C, 15 min)",
            StepKind.CLEANUP, ((pellet, InputRole.TEMPLATE), (buffer, InputRole.CONDITION)),
            (kept, spent), source=METHODS, changes_molecule=False)
    g.discard(spent, "Residual bead material after eluate recovery; exact DNA carryover open.")
    return kept


def protocol_graph() -> ProtocolGraph:
    g = ProtocolGraph(TITLE, authority=SOURCE)
    capture = g.input("capture", "p-t3-nb01 (/5Phos/), representative canonical capture barcode",
        MaterialKind.OLIGO, state=_single("p-t3-nb01", CAPTURE, phosphate=True), source=TABLE)
    tether = g.input("tether", "seqTether", MaterialKind.OLIGO,
        state=_single("seqTether", SEQ_TETHER), source=TABLE)
    low_te = g.input("low_te", "equimolar capture and seqTether in low TE", MaterialKind.CONDITION, source=METHODS)
    duplex = g.product("capture_duplex", "freshly duplexed capture/seqTether", MaterialKind.ADAPTER,
        state=_duplex(), source=TABLE + "; partition derived by comparison of table rows")
    g.react("duplex_capture", "Anneal capture to seqTether (95 °C 2 min; cool at RT 1 h)", StepKind.HYBRIDIZATION,
        ((capture, InputRole.TEMPLATE), (tether, InputRole.STRUCTURAL), (low_te, InputRole.CONDITION)), (duplex,), source=METHODS)
    # Explicit local display dimensions are schematic, not measured telomere lengths.
    end = TelomereEnd(repeat="TTAGGG", duplex_copies=3, overhang_copies=2, subtelomere_bases=16)
    gdna = g.input("genomic_dna", "Recovered HMW genomic DNA, native chromosome termini",
        MaterialKind.BIOLOGICAL, state=end.scene(), primary=True, source=METHODS + "; representative TTAGGG register and drawn lengths are schematic")
    input_qc_source = ("Sanchez et al., published Methods, HMW DNA isolation and quantification "
                       "and Telomere capture sequencing nanopore library preparation (PMC11189511, lines 138, 158)")
    qc_sample = g.product("hmw_quantification_sample", "HMW DNA analytical sample", MaterialKind.QC,
                          state=gdna.state)
    hmw_stock = g.product("retained_hmw_dna", "HMW DNA stock retained for the capture preparation",
                          MaterialKind.MOLECULAR, state=gdna.state)
    g.react("allocate_hmw_quantification", "Separate the HMW DNA quantification sample",
            StepKind.SPLIT, ((gdna, InputRole.TEMPLATE),), (qc_sample, hmw_stock),
            source=input_qc_source, changes_molecule=False)
    qubit = g.input("hmw_qubit", "Qubit BR dsDNA assay for recovered HMW DNA", MaterialKind.CONDITION,
                     source=input_qc_source)
    analyzed = g.product("hmw_quantification_analyzed", "Assayed HMW DNA sample", MaterialKind.QC)
    estimate = g.product("hmw_dna_concentration", "Measured HMW genomic DNA concentration",
                         MaterialKind.CONDITION)
    g.react("measure_hmw_concentration", "Measure HMW DNA concentration using Qubit",
            StepKind.GENERIC, ((qc_sample, InputRole.TEMPLATE),(qubit, InputRole.CONDITION)),
            (analyzed, estimate), source=input_qc_source, changes_molecule=False)
    g.mark_terminal(Terminal(analyzed.id, Disposition.QC, "Separate analytical sample. Volume unassigned."))
    capture_input = g.product("hmw_capture_input", "Approximately 3 µg HMW DNA allocated for capture",
                              MaterialKind.MOLECULAR, state=hmw_stock.state)
    hmw_remainder = g.product("hmw_stock_remainder", "HMW DNA stock outside the capture allocation, if any",
                              MaterialKind.MOLECULAR, state=hmw_stock.state)
    g.react("allocate_hmw_capture", "Allocate the source-specified genomic DNA mass",
            StepKind.SPLIT, ((hmw_stock, InputRole.TEMPLATE),(estimate, InputRole.CONDITION)),
            (capture_input, hmw_remainder), source=input_qc_source, changes_molecule=False)
    g.mark_terminal(Terminal(hmw_remainder.id, Disposition.UNRESOLVED,
                             "The availability and fate of any unallocated stock are unassigned."))
    g.declare_reviewed_scope(("allocate_hmw_quantification", qubit.id, "measure_hmw_concentration",
                              "allocate_hmw_capture"), input_qc_source)
    hybrid = g.product("capture_hybrid", "INFERRED — representative capture register at native telomere",
        MaterialKind.MOLECULAR,
        state=_telomere_capture(chromosome=capture_input.state, capture_duplex=duplex.state),
        source=METHODS + "; annealing register is schematic")
    g.react("anneal_capture", "INFERRED — capture telomere arm annealed in one representative register",
        StepKind.HYBRIDIZATION, ((capture_input, InputRole.TEMPLATE), (duplex, InputRole.STRUCTURAL)), (hybrid,),
        source=METHODS, changes_molecule=False)
    ligase = g.input("capture_ligase", "4000 U T4 DNA ligase", MaterialKind.CATALYST, source=METHODS)
    capture_conditions = g.input("capture_ligation_conditions", "rCutSmart buffer, ATP and water in the 100 µL ligation",
        MaterialKind.CONDITION, source=METHODS)
    tagged = g.product("tagged", "capture-oligo-ligated chromosome ends; connectivity unresolved",
        MaterialKind.MOLECULAR, state=_product_state("post-ligation DNA", hybrid.state), inferred=True, source=METHODS)
    # The duplex has already entered hybrid. Do not consume the same aliquot again.
    # NICK_SEALING classifies source-stated ligation within this preassembled
    # complex only; it does not establish a particular sealed nick or substrate bond.
    g.react("ligate_capture", "INFERRED — unresolved product connectivity after capture ligation (37 °C overnight)",
        StepKind.NICK_SEALING, ((hybrid, InputRole.TEMPLATE), (ligase, InputRole.CATALYST),
                            (capture_conditions, InputRole.CONDITION)), (tagged,),
        source=METHODS, geometry=AdapterLigationGeometry.unavailable(
            "The capture 3′ hydroxyl faces the C-rich 5′ terminus across the representative gap. "
            "The native 5′ modification and the bond made by the prior ligase remain unresolved.",
            hybrid.state))
    heat = g.input("capture_ligase_inactivation", "65 °C for 10 minutes",
                   MaterialKind.CONDITION, source=METHODS)
    inactivated = g.product("capture_heat_treated", "Heat-inactivated capture ligation in the same tube",
                             MaterialKind.MOLECULAR, state=tagged.state, inferred=True)
    g.react("inactivate_capture_ligase", "Heat-inactivate the capture ligation before gap filling",
            StepKind.THERMAL_TREATMENT, ((tagged, InputRole.TEMPLATE), (heat, InputRole.CONDITION)),
            (inactivated,), changes_molecule=False, source=METHODS)
    polymerase = g.input("pol_iv", "4 U Sulfolobus DNA polymerase IV", MaterialKind.CATALYST, source=METHODS)
    gap_nucleotides = g.input("gap_nucleotides", "dNTPs added for gap filling", MaterialKind.MOLECULAR, source=METHODS)
    gap_conditions = g.input("gap_fill_conditions", "ThermoPol buffer, fresh ATP and water added to the same tube",
        MaterialKind.CONDITION, source=METHODS)
    filled = g.product("gap_filled", "INFERRED — potential-gap-filled capture/telomere assembly",
        MaterialKind.MOLECULAR, state=_product_state("post-Pol-IV DNA", inactivated.state.assembly, gap_filled=True,
                                             barcode=inactivated.state.unplaced_segments[0]), inferred=True, source=METHODS)
    g.react("gap_fill", "INFERRED — fill potential gaps; tract unresolved (56 °C 2 min; 72 °C 15 min, 500 RPM)", StepKind.EXTENSION,
        ((inactivated, InputRole.TEMPLATE), (polymerase, InputRole.CATALYST),
         (gap_nucleotides, InputRole.STRUCTURAL), (gap_conditions, InputRole.CONDITION)), (filled,), source=METHODS)
    g.declare_reviewed_scope((heat.id, "inactivate_capture_ligase"), METHODS)
    post_capture = _cleanup(g, filled, "capture_cleanup", "1.6×", "post-capture library, 60 µL ONT EB")
    motor_stock = Scene()
    motor_stock.strand("sequencing adapter stock", [
        Segment("historical ONT adapter", "[AMII (R9) stock]",
                placeholder=True),
    ], label="Named adapter stock; native strands and ends unassigned")
    motor = g.input("motor_adapter", "5 µL ONT AMII (R9) sequencing adapter mix",
        MaterialKind.ADAPTER, state=motor_stock, source=METHODS)
    motor_ligase = g.input("motor_ligase", "10 µL Quick T4 DNA ligase",
        MaterialKind.CATALYST, source=METHODS)
    motor_conditions = g.input("motor_conditions", "20 µL 5× Quick ligase buffer and 5 µL water",
        MaterialKind.CONDITION, source=METHODS)
    ligated = g.product("motor_ligated", "INFERRED — ONT adapter-ligated captured chromosome ends", MaterialKind.LIBRARY,
        state=_product_state("ONT adapter-ligated DNA", post_capture.state.assembly, gap_filled=True, motor=True,
                             barcode=post_capture.state.unplaced_segments[0]), inferred=True, source=METHODS)
    g.react("ligate_motor", "INFERRED — ligate ONT adapter; assembly unresolved (complete post-capture eluate, RT 1 h)", StepKind.LIGATION,
        ((post_capture, InputRole.TEMPLATE), (motor, InputRole.STRUCTURAL),
         (motor_ligase, InputRole.CATALYST), (motor_conditions, InputRole.CONDITION)),
        (ligated,), source=METHODS, geometry=AdapterLigationGeometry.unavailable(
            "The complete post-capture eluate receives the AMII stock in the selected R9 workflow. "
            "The selected recipient view retains the source seqTether 3′ extension as a local window. "
            "The exact AMII strands, occupied end and sealed junction remain unresolved.",
            post_capture.state.assembly, motor.state))
    library = _cleanup(g, ligated, "motor_cleanup", "1.1×", "DTM nanopore sequencing library stock")
    load_condition = g.input("flowcell_load_condition", "R9.4.1 PromethION on P2Solo in the inherited route",
                             MaterialKind.CONDITION, source=METHODS)
    aliquot = g.product("flowcell_loading_aliquot", "Selected nanopore library aliquot",
                        MaterialKind.MOLECULAR, state=library.state, inferred=library.inferred)
    remainder = g.product("unloaded_library", "Library stock outside the loading allocation",
                          MaterialKind.MOLECULAR, state=library.state, inferred=library.inferred)
    g.react("allocate_flowcell_load", "Select the adapter-ligated contribution for flow-cell loading",
            StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (aliquot, remainder),
            changes_molecule=False, source=METHODS)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                             "Stock outside the selected loading contribution. Any remainder is unquantified."))
    loaded = g.product("loaded_library", "Representative host telomere library loaded on the flow cell",
                       MaterialKind.LIBRARY,state=aliquot.state,inferred=aliquot.inferred)
    g.react("load_flowcell", "Load 20–50 fmol in the inherited R9.4.1 workflow", StepKind.GENERIC,
            ((aliquot,InputRole.TEMPLATE),(load_condition,InputRole.CONDITION)), (loaded,),
            changes_molecule=False,source=METHODS)
    g.sequence(loaded, SequencingPlan(
        acquired_roles=("Sequencing output",),
        limitation="The R9.4.1 workflow uses AMII and a PromethION flow cell. Exact historical "
                   "adapter strands, the accepting strand and sealed junctions remain open.",
    ))
    # Explicit curator-written scope; newly generated nodes do not enrol themselves.
    g.declare_reviewed_scope(("capture", "tether"), TABLE)
    g.declare_reviewed_scope((
        "low_te", "genomic_dna", "capture_ligase", "capture_ligation_conditions",
        "pol_iv", "gap_nucleotides", "gap_fill_conditions", "capture_cleanup_beads",
        "motor_adapter", "motor_ligase", "motor_conditions", "motor_cleanup_beads",
        "duplex_capture", "anneal_capture", "ligate_capture", "gap_fill",
        "capture_cleanup", "capture_cleanup_buffer", "capture_cleanup_elute",
        "ligate_motor", "motor_cleanup", "motor_cleanup_buffer", "motor_cleanup_elute", "motor_cleanup_eluate",
        "flowcell_load_condition", "allocate_flowcell_load", "load_flowcell", "loaded_library"), METHODS)
    return g.require_publishable()
