"""Molecular model for Oxford Nanopore SQK-NBD114.24 native barcoding."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from copy import deepcopy
from dataclasses import replace

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, complement_segments, feature, oligo, revcomp
from endprep import EndPreparedDuplex, dA_tailed_scene
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind, Terminal
from protocol_model import role

# ONT CHTD_500 v1 rev AV, section 15.
LA_TOP = "CCTGTACTTCGTTCAGTTACGTATTGCT"
NATIVE_ADAPTER_BOTTOM = "ACGTAACTGAACGAAGTACAGG"

TITLE = "Oxford Nanopore Native Barcoding V14 — SQK-NBD114.24"
NOTES = "01_native-barcoding-v14.html"
SOURCE = ('Commercial defining source: Oxford Nanopore '
          '<a href="https://nanoporetech.com/document/ligation-sequencing-gdna-native-barcoding-v14-sqk-nbd114-24">'
          'NBE_9169_v114 rev X (15 Jul 2026)</a>; barcode flanks and Native Adapter strands from the '
          '<a href="https://nanoporetech.com/document/chemistry-technical-document">Chemistry Technical '
          'Document</a> CHTD_500 v1 rev AV, sections 14–15.')

NATIVE_BARCODES = {
    "NB01": "CACAAAGACACCGACAACTTTCTT", "NB02": "ACAGACGACTACAAACGGAATCGA",
    "NB03": "CCTGGTAACTGGGACACAAGACTC", "NB04": "TAGGGAAACACGATAGAATCCGAA",
    "NB05": "AAGGTTACACAAACCCTGGACAAG", "NB06": "GACTACTTTCTGCCTTTGCGAGAA",
    "NB07": "AAGGATTCATTCCCACGGTAACAC", "NB08": "ACGTAACTTGGTTTGTTCCCTGAA",
    "NB09": "AACCAAGACTCGCTGTGCCTAGTT", "NB10": "GAGAGGACAAAGGTTTCAACGCTT",
    "NB11": "TCCATTCCCTCCGATAGATGAAAC", "NB12": "TCCGATTCTGCTTCTTTCTACCTG",
    "NB13": "AGAACGACTTCCATACTCGTGTGA", "NB14": "AACGAGTCTCTTGGGACCCATAGA",
    "NB15": "AGGTCTACCTCGCTAACACCACTG", "NB16": "CGTCAACTGACAGTGGTTCGTACT",
    "NB17": "ACCCTCCAGGAAAGTACCTCTGAT", "NB18": "CCAAACCCAACAACCTAGATAGGC",
    "NB19": "GTTCCTCGTGCAGTGTCAAGAGAT", "NB20": "TTGCGTCCTGTTACGAGAACTCAT",
    "NB21": "GAGCCTCTCATTGTCCGTTCTCTA", "NB22": "ACCACTGCCATGTATCAAAGTACG",
    "NB23": "CTTACTACCCAGTGAACCTCCTCG", "NB24": "GCATAGTTCTGCATGATGGGTTAG",
}
NB01 = NATIVE_BARCODES["NB01"]
# CHTD_500 v1 rev AV section 14 ("Barcode flanking sequences"), written 5'->3' around
# the forward barcode and its reverse complement respectively.
NB_FLANK_FORWARD = ("AAGGTTAA", "CAGCACCT")
NB_FLANK_REVERSE = ("GGTGCTG", "TTAACCTTAGCAAT")
INSERT = Construct([Segment("genomic DNA", "X" *42, placeholder=True)], name="genomic DNA")
# The product guide specifies dA-tailing;5′ phosphate identity is not established
# by that phrase alone. Native barcode joining requires prepared ligatable ends.
END_PREP = EndPreparedDuplex(INSERT, five_prime_phosphate=True, three_prime_overhang="A")

BARCODE_FEATURE = feature("native_barcode", "sample_index", "whitelist",
                          whitelist="Oxford Nanopore NB01–NB24 published barcode set")
MOTOR_ADAPTER_NAME = "Native Adapter"
MOTOR_LIMITATION = (
    "This NB01 example represents a fragment with both ends ligated, as depicted by the V14 "
    "product workflow. The assembly uses the published Native Adapter DNA strands and inferred "
    "barcode flanks. Exact motor placement, read clipping and the fraction of fully adapted "
    "molecules remain open."
)
WORKFLOW_FIGURE = (
    "https://a.storyblok.com/f/196663/09b9f4ca67/"
    "nbd114_genomic_dna_workflow-4ujn7jlsr5zxyosetdkkst-4bf582be8a3ba234c4a7e4d91a8c5185.svg"
)
ADAPTER_SOURCE = SOURCE + " V14 kit workflow: " + WORKFLOW_FIGURE

END_PREP_PROGRAM = ((20, 5), (65, 5))
BARCODE_LIGATION_MIN = 20
NATIVE_ADAPTER_LIGATION_MIN = 20


def native_adapter_scene():
    core = revcomp(NATIVE_ADAPTER_BOTTOM)
    if not LA_TOP.startswith(core):
        raise ValueError("the published Native Adapter strands do not share an antiparallel core")
    sc = Scene()
    overhang = Segment("Native Adapter 3′ overhang", LA_TOP[len(core):])
    sc.strand("NA top", [Segment("NA paired core", core), overhang], label="Native Adapter top")
    sc.anneal("NA bottom", [Segment("NA bottom", NATIVE_ADAPTER_BOTTOM)], to="NA top",
              pair=("NA bottom", "NA paired core"), label="Native Adapter bottom")
    sc.overhang("NA top", overhang.name, polarity="3-prime", owner="adapter")
    return sc


def barcode_adapter_scene():
    """End register inferred from the same-kit analysis contexts and V14 workflow."""
    forward_left, forward_right = NB_FLANK_FORWARD
    reverse_left, reverse_right = NB_FLANK_REVERSE
    forward = [
        Segment("Forward outer flank", forward_left, inferred=True),
        Segment("Forward NB01", NB01, "cbc", feature=BARCODE_FEATURE),
        Segment("Forward inner flank", forward_right[:len(reverse_left)], inferred=True),
        Segment("Barcode terminal dT", forward_right[len(reverse_left):], inferred=True),
    ]
    reverse = [
        Segment("Reverse inner flank", reverse_left, inferred=True),
        Segment("Reverse NB01", revcomp(NB01), "cbc", feature=BARCODE_FEATURE),
        Segment("Reverse outer flank", reverse_right[:len(forward_left)], inferred=True),
        Segment("Barcode 3′ hook", reverse_right[len(forward_left):], inferred=True),
    ]
    sc = Scene()
    sc.strand("forward barcode", forward, label="Inferred NB01 forward arm")
    sc.anneal("reverse barcode", reverse, to="forward barcode",
              pair=("Reverse NB01", "Forward NB01"), label="Inferred NB01 reverse arm")
    sc.overhang("forward barcode", "Barcode terminal dT", polarity="3-prime", owner="adapter")
    sc.overhang("reverse barcode", "Barcode 3′ hook", polarity="3-prime", owner="substrate")
    return sc


def paired_dna(parts, genomic, label):
    """Both ends are adapted with copies of the same barcode and adapter species."""
    opposite_insert, = complement_segments([genomic], suffix=" opposite")
    complement = [opposite_insert if part is genomic else replace(part, name=part.name + " opposite")
                  for part in parts]
    sc = Scene()
    sc.strand("DNA", parts, label=label)
    sc.anneal("opposite DNA", complement, to="DNA",
              pair=(genomic.name + " opposite", genomic.name))
    return sc


def barcoded_scene(prepared, barcode):
    left = barcode.strands["forward barcode"].segs
    right = barcode.strands["reverse barcode"].segs
    insert, tail = prepared.strands["top"].segs
    sc = paired_dna([*left, insert, tail, *right], insert, "Inferred NB01 at both insert ends")
    sc.junction("DNA", left[-1].name, insert.name, "Barcode dT-to-insert junction")
    sc.junction("DNA", tail.name, right[0].name, "Insert dA-to-barcode junction")
    sc.overhang("DNA", right[-1].name, polarity="3-prime", owner="substrate")
    sc.overhang("opposite DNA", right[-1].name + " opposite",
                polarity="3-prime", owner="substrate")
    sc.strand("residual classes", [role("Other barcoding products and unligated DNA")],
              label="Independent companion molecules")
    return sc


def adapted_scene(barcoded, adapter):
    left = adapter.strands["NA top"].segs
    right = adapter.strands["NA bottom"].segs
    body = barcoded.strands["DNA"].segs
    genomic = next(part for part in body if part.name == INSERT.segments[0].name)
    sc = paired_dna([*left, *body, *right], genomic, "Inferred fully ligated NB01 genomic DNA")
    sc.junction("DNA", left[-1].name, body[0].name, "Native Adapter-to-NB01 junction")
    sc.junction("DNA", body[-1].name, right[0].name, "NB01-to-Native Adapter junction")
    sc.note("DNA", "The motor associates with the Native Adapter. Exact motor position remains open.")
    for name in ("other samples", "residual classes"):
        strand = barcoded.strands[name]
        sc.strand(name, strand.segs, label=strand.label)
    return sc


def oligos():
    yield oligo("Native Adapter top", [Segment("Native Adapter top", LA_TOP, "r2")])
    yield oligo("Native Adapter bottom", [Segment("Native Adapter bottom", NATIVE_ADAPTER_BOTTOM, "r2")])
    for name, forward in NATIVE_BARCODES.items():
        yield oligo(f"{name} forward", [Segment("native barcode", forward, "cbc",
                                                feature=BARCODE_FEATURE)])
        yield oligo(f"{name} reverse", [Segment("native barcode reverse", revcomp(forward),
                                                "cbc", feature=BARCODE_FEATURE)])


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE)
    dna = g.input("dna", "Endogenous genomic DNA sample; optional control volume filled with sample DNA",
                  MaterialKind.MOLECULAR,
                  state=INSERT,
                  primary=True)
    repair = g.input("repair_mix", "NEBNext FFPE DNA Repair Mix and Ultra II End-prep enzymes",
                     MaterialKind.CATALYST)
    tailed = g.product("tailed", "repaired dA-tailed genomic DNA",
                       MaterialKind.MOLECULAR, state=dA_tailed_scene(END_PREP))
    g.react("end_prep", "Repair DNA ends and add one 3-prime dA (20 °C 5 min, 65 °C 5 min)",
            StepKind.END_REPAIR,
            ((dna, InputRole.TEMPLATE), (repair, InputRole.CATALYST)), (tailed,))
    beads_1 = g.input("end_prep_beads", "15 µl AMPure XP Beads, 80% ethanol washes, water elution",
                      MaterialKind.SELECTION)
    tailed_clean = g.product("tailed_clean", "bead-purified dA-tailed DNA",
                             MaterialKind.MOLECULAR, state=tailed.state)
    end_prep_waste = g.product("end_prep_waste", "end-prep supernatant and ethanol washes",
                               MaterialKind.WASTE)
    g.react("end_prep_cleanup", "Clean up each end-prep reaction on AMPure XP beads",
            StepKind.CLEANUP,
            ((tailed, InputRole.TEMPLATE), (beads_1, InputRole.SELECTION)),
            (tailed_clean, end_prep_waste))
    g.discard(end_prep_waste, "unbound end-prep reaction components removed with the supernatant")
    end_prep_sample = g.product("end_prep_sample", "1 µL of each end-prep eluate for Qubit",
                                MaterialKind.QC, state=tailed_clean.state)
    end_prep_stock = g.product("end_prep_stock", "Remaining end-prep eluate from the same sample",
                               MaterialKind.MOLECULAR, state=tailed_clean.state)
    g.react("sample_end_prep", "Separate an analytical aliquot from each sample",
            StepKind.SPLIT, ((tailed_clean, InputRole.TEMPLATE),),
            (end_prep_sample, end_prep_stock), changes_molecule=False)
    qubit = g.input("qubit_assay", "Qubit dsDNA HS assay", MaterialKind.CONDITION, source=SOURCE)
    end_prep_concentration = g.product("end_prep_concentration", "Measured dsDNA concentration",
                                       MaterialKind.CONDITION)
    measured_end_prep = g.product("measured_end_prep", "Completed end-prep Qubit assay",
                                    MaterialKind.QC)
    g.react("measure_end_prep", "Quantify each separate aliquot by Qubit",
            StepKind.GENERIC, ((end_prep_sample, InputRole.TEMPLATE),
                               (qubit, InputRole.CONDITION)),
            (end_prep_concentration, measured_end_prep), changes_molecule=False, source=SOURCE)
    g.mark_terminal(Terminal(measured_end_prep.id, Disposition.QC, "Outside the barcode ligation."))
    normalise = g.input("equimolar_rule", "Select an equimolar contribution per sample",
                        MaterialKind.CONDITION)
    normalised = g.product("normalised", "equimolar end-prepped DNA for barcode ligation",
                           MaterialKind.MOLECULAR, state=tailed_clean.state)
    leftover = g.product("leftover", "end-prepped DNA not taken into barcode ligation",
                         MaterialKind.MOLECULAR, state=tailed_clean.state)
    g.react("normalise", "Take an equimolar mass of each sample into barcode ligation",
            StepKind.SAMPLING,
            ((end_prep_stock, InputRole.TEMPLATE), (end_prep_concentration, InputRole.CONDITION),
             (normalise, InputRole.CONDITION)),
            (normalised, leftover), changes_molecule=False)
    g.mark_terminal(Terminal(leftover.id, Disposition.UNRESOLVED,
                             "Not sampled into barcode ligation; source does not prescribe disposal."))
    barcode_stock = barcode_adapter_scene()
    barcode_end = AdapterLigationGeometry.known(
        "cohesive", normalised.state, barcode_stock,
        statement="KIT24 depicts the barcode dT pairing with the insert dA. The same-kit "
                  "forward and reverse flanks support the inferred NB01 end register.",
        contact_pairs=((barcode_stock.overhangs[0], normalised.state.overhangs[0]),))
    barcode = g.input("barcode_adapter", "Inferred dT-tailed NB01 barcode duplex",
                      MaterialKind.ADAPTER, state=barcode_stock, inferred=True,
                      source=ADAPTER_SOURCE)
    ligase_1 = g.input("barcode_ligase", "NEB Blunt/TA Ligase Master Mix", MaterialKind.CATALYST)
    barcoded = g.product("barcoded", "native-barcoded DNA sample",
                         MaterialKind.MOLECULAR, state=barcoded_scene(normalised.state, barcode.state), inferred=True,
                         source=ADAPTER_SOURCE)
    barcode_residual = g.product("barcode_residual", "unligated/partially barcoded DNA and off-products",
                                 MaterialKind.MOLECULAR, state=normalised.state, inferred=True)
    g.react("barcode", "Ligate one Native Barcode adapter per sample (20 min, room temperature)",
            StepKind.LIGATION,
            ((normalised, InputRole.TEMPLATE), (barcode, InputRole.STRUCTURAL),
             (ligase_1, InputRole.CATALYST)), (barcoded, barcode_residual), geometry=barcode_end)
    edta = g.input("edta", "EDTA (4 µl per well)", MaterialKind.CONDITION)
    stopped = g.product("stopped", "EDTA-stopped barcode ligation",
                        MaterialKind.MOLECULAR, state=barcoded.state, inferred=True,
                        source=ADAPTER_SOURCE)
    g.react("stop", "Stop each barcode ligation with EDTA", StepKind.QUENCHING,
            ((barcoded, InputRole.TEMPLATE), (barcode_residual, InputRole.TEMPLATE),
             (edta, InputRole.CONDITION)), (stopped,),
            changes_molecule=False)
    others = g.input("other_barcoded", "other EDTA-stopped barcode ligations "
                     "(different NB barcodes, processed in parallel)", MaterialKind.MOLECULAR)
    pool_view = deepcopy(stopped.state)
    pool_view.strand("other samples", [role("Other independently barcoded genomic DNA populations")],
                     label="Independent pool members")
    pooled = g.product("pooled", "pool of all barcoded samples",
                       MaterialKind.MOLECULAR, state=pool_view, inferred=True,
                       source=SOURCE + " (distinct sample populations)")
    g.react("pool", "Pool the entire volume of every barcoded sample", StepKind.POOL,
            ((stopped, InputRole.TEMPLATE), (others, InputRole.TEMPLATE)), (pooled,),
            changes_molecule=False)
    beads_2 = g.input("pool_beads", "0.4X AMPure XP Beads, 700 µl SFB washes, "
                      "water elution at 37 °C", MaterialKind.SELECTION)
    pooled_clean = g.product("pooled_clean", "bead-purified barcoded pool",
                             MaterialKind.MOLECULAR, state=pooled.state, inferred=True,
                             source=SOURCE + " (distinct sample populations)")
    pool_waste = g.product("pool_waste", "pool supernatant (unligated barcode adapters, "
                           "ligase, EDTA) and SFB washes", MaterialKind.WASTE)
    g.react("pool_cleanup", "Clean up the pooled barcode ligations", StepKind.CLEANUP,
            ((pooled, InputRole.TEMPLATE), (beads_2, InputRole.SELECTION)),
            (pooled_clean, pool_waste))
    g.discard(pool_waste, "unbound material removed with the bead supernatant and washes")
    native = g.input("native_adapter", "motor-loaded Native Adapter",
                     MaterialKind.ADAPTER, state=native_adapter_scene(),
                     source=SOURCE + " (published DNA strands and associated motor)")
    ligase_2 = g.input("native_ligase", "Quick T4 DNA Ligase",
                       MaterialKind.CATALYST)
    ligation_buffer = g.input("native_ligation_buffer", "NEBNext Quick Ligation Reaction Buffer",
                             MaterialKind.CONDITION, source=SOURCE)
    library = g.product("library", "Motor-adapted native-barcode library",
                        MaterialKind.LIBRARY, state=adapted_scene(pooled_clean.state, native.state),
                        inferred=True, source=ADAPTER_SOURCE)
    hook_residual = g.product("hook_residual", "unligated/partially Native-Adapter-adapted pool and off-products",
                              MaterialKind.MOLECULAR, state=pooled_clean.state, inferred=True)
    g.react("native_adapter_ligation", "Attach Native Adapter to the pooled library "
            "(20 min, room temperature)", StepKind.LIGATION,
            ((pooled_clean, InputRole.TEMPLATE), (native, InputRole.STRUCTURAL),
             (ligase_2, InputRole.CATALYST), (ligation_buffer, InputRole.CONDITION)), (library,hook_residual),
            geometry=AdapterLigationGeometry.known(
                "cohesive", pooled_clean.state, native.state,
                statement="The published Native Adapter 3′ ATTGCT pairs with the inferred barcode "
                          "3′ AGCAAT, supporting the Kit 24 depicted two-ended assembly.",
                contact_pairs=((native.state.overhangs[0], pooled_clean.state.overhangs[0]),)))
    beads_3 = g.input("library_beads", "20 µl AMPure XP Beads, 125 µl LFB or SFB washes "
                      "(not ethanol), Elution Buffer at 37 °C", MaterialKind.SELECTION)
    library_clean = g.product("library_clean", "bead-purified native-barcode library",
                              MaterialKind.LIBRARY, state=library.state, inferred=True,
                              source=ADAPTER_SOURCE)
    library_waste = g.product("library_waste", "ligation supernatant (unligated Native "
                              "Adapter) and LFB/SFB washes", MaterialKind.WASTE)
    g.react("library_cleanup", "Clean up the adapted library; LFB enriches ≥3 kb, SFB keeps all sizes",
            StepKind.CLEANUP,
            ((library, InputRole.TEMPLATE), (hook_residual, InputRole.TEMPLATE),
             (beads_3, InputRole.SELECTION)),
            (library_clean, library_waste))
    g.discard(library_waste, "unbound material removed with the bead supernatant and washes")
    qc = g.product("quantification_aliquot", "1 µL of eluate for Qubit quantification",
                   MaterialKind.QC, state=library_clean.state)
    quantified = g.product("quantified_library_stock", "Remaining library stock after Qubit sampling",
                           MaterialKind.LIBRARY, state=library_clean.state)
    g.react("allocate_qc", "Take a Qubit aliquot from the purified library", StepKind.SPLIT,
            ((library_clean, InputRole.TEMPLATE),), (qc, quantified))
    final_concentration = g.product("final_concentration", "Measured concentration of purified library",
                                    MaterialKind.CONDITION)
    measured_library = g.product("measured_library", "Completed purified library Qubit assay",
                                 MaterialKind.QC)
    g.react("measure_library", "Quantify the purified library aliquot by Qubit",
            StepKind.GENERIC, ((qc, InputRole.TEMPLATE), (qubit, InputRole.CONDITION)),
            (final_concentration, measured_library), changes_molecule=False, source=SOURCE)
    g.mark_terminal(Terminal(measured_library.id, Disposition.QC, "Outside the loaded library."))
    loading_rule = g.input("loading_rule", "Select the fragment-length-appropriate DNA input",
                           MaterialKind.CONDITION)
    aliquot = g.product("loading_aliquot", "Selected DNA library contribution for one flow cell",
                        MaterialKind.LIBRARY, state=library_clean.state)
    remainder = g.product("loading_remainder", "Remaining quantified library stock",
                           MaterialKind.LIBRARY, state=library_clean.state)
    g.react("allocate_loading", "Allocate the DNA contribution for one flow cell", StepKind.SPLIT,
            ((quantified, InputRole.TEMPLATE), (final_concentration, InputRole.CONDITION),
             (loading_rule, InputRole.CONDITION)),
            (aliquot, remainder))
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED, "Later use is unassigned."))
    elution_buffer = g.input("loading_elution_buffer", "Elution Buffer for the 12 µL DNA contribution",
                             MaterialKind.CONDITION)
    adjusted = g.product("loading_dilution", "Selected library in 12 µL Elution Buffer",
                         MaterialKind.LIBRARY, state=aliquot.state)
    g.react("adjust_loading_volume", "Adjust the selected library to 12 µL in Elution Buffer",
            StepKind.GENERIC, ((aliquot, InputRole.TEMPLATE), (elution_buffer, InputRole.CONDITION)),
            (adjusted,), changes_molecule=False)
    buffer = g.input("sequencing_buffer", "37.5 µL Sequencing Buffer (SB)",
                     MaterialKind.CONDITION)
    loading_medium = g.input("loading_medium", "25.5 µL Library Beads (LIB), or Library Solution (LIS) for viscous libraries",
                             MaterialKind.CONDITION)
    loaded = g.product("prepared_loading_mix", "75 µL library mix for the SpotON sample port",
                       MaterialKind.LIBRARY, state=library_clean.state)
    g.react("prepare_loading", "Mix the 12 µL library contribution with the loading reagents",
            StepKind.GENERIC, ((adjusted, InputRole.TEMPLATE), (buffer, InputRole.CONDITION),
                               (loading_medium, InputRole.CONDITION)), (loaded,), changes_molecule=False)
    load_source = SOURCE + " Priming and loading the MinION/GridION flow cell."
    flow_cell = g.input("flow_cell", "R10.4.1 MinION/GridION flow cell",
                        MaterialKind.CONDITION, source=load_source)
    priming_mix = g.input("priming_mix", "Separate Flow Cell Flush/Tether priming mix",
                          MaterialKind.CONDITION, source=load_source)
    primed = g.product("primed_flow_cell", "Flow cell primed via its separate priming port",
                       MaterialKind.CONDITION)
    g.react("prime_flow_cell", "Prime the flow cell without introducing library DNA",
            StepKind.GENERIC, ((flow_cell, InputRole.CONDITION), (priming_mix, InputRole.CONDITION)),
            (primed,), changes_molecule=False, source=load_source)
    delivered = g.product("loaded_library", "Prepared library loaded onto the flow cell",
                          MaterialKind.LIBRARY, state=loaded.state)
    g.react("load_spoton", "Load the library through the separate SpotON sample port",
            StepKind.GENERIC, ((loaded, InputRole.TEMPLATE), (primed, InputRole.CONDITION)),
            (delivered,), changes_molecule=False, source=load_source)
    g.declare_reviewed_scope((flow_cell.id, priming_mix.id, "prime_flow_cell", "load_spoton", delivered.id), load_source)
    g.declare_reviewed_scope((ligation_buffer.id,), SOURCE)
    g.sequence(delivered, SequencingPlan(
        library=Construct(tuple(delivered.state.strands["DNA"].segs),
                          name="One strand of the inferred doubly adapted NB01 library"),
        acquired_roles=("Nanopore strand",),
        read_uses={"Nanopore strand": "Yes — analyze genomic reads after inline barcode demultiplexing"},
        limitation=MOTOR_LIMITATION))
    g.declare_reviewed_scope(("dna", "repair_mix", "end_prep", "end_prep_beads",
                              "end_prep_cleanup", "sample_end_prep", "qubit_assay", "measure_end_prep",
                              "equimolar_rule", "normalise",
                              "barcode_adapter", "barcode_ligase", "barcode", "edta", "stop",
                              "other_barcoded", "pool", "pool_beads", "pool_cleanup",
                              "native_adapter", "native_ligase", "native_adapter_ligation",
                              "library_beads", "library_cleanup", "library_clean", "allocate_qc",
                              "measure_library", "loading_rule", "allocate_loading", elution_buffer.id, "adjust_loading_volume", "sequencing_buffer",
                              "loading_medium", "prepare_loading", "prepared_loading_mix"), SOURCE)
    return g.require_publishable()
