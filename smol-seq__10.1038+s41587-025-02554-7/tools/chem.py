"""smol-seq: bead-immobilized barcode structure-switching aptamers read by sequencing.

Source: Tan and Fraser, Nat Biotechnol 2026 (PMC12807852), Methods 'Ligand-binding
assay' and 'Multiplexing and sequencing of bSSAs'; oligos from Supplementary Data 1
(MOESM2 sheet 'SuppData1 Oligonucleotides').  The drawn sensor is the mefloquine (MQ)
bSSA with barcode 1, one of nine barcode SROs (MQ, ATP, PQ x three barcodes) pooled in
the sequenced experiment; the other sensors follow the same published SRO design.
"""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from assembly_geometry import pcr_product
import illumina as il
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, feature, revcomp
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind)
from protocol_model import molecule, role

TITLE = "smol-seq — small-molecule sequencing"
NOTES = "01_smol_seq.html"
SOURCE = ('Tan and Fraser, <i>Nature Biotechnology</i> (2026), '
          '<a href="https://doi.org/10.1038/s41587-025-02554-7">doi:10.1038/s41587-025-02554-7</a>; '
          'oligos from Supplementary Data 1.')
SUMMARY = ("A bead-immobilized ligand-binding oligo (LBO) holds a barcoded short release oligo (SRO) "
           "by a short stem; cognate ligand switches the LBO into a stem-loop and releases the SRO. "
           "Released and boiled-off SROs are amplified in two PCR rounds and counted by sequencing.")
CAVEAT = ("The drawn sensor is the mefloquine bSSA with barcode 1; nine barcode SROs (ATP, mefloquine, "
          "piperaquine; three barcodes each) were pooled in the sequenced experiment. The SRO's random "
          "N5–7 diversity region is drawn as 6 N. INFERRED — i5/i7 index lengths and the sequencing "
          "primers are not stated (the paper reports ~4 million 50-bp single-end MiSeq reads); the "
          "standard TruSeq Read 1 primer is inferred from the source-built Read 1 site and index "
          "windows are drawn as 8 nt.")

ANALYTE_BARCODE = feature("analyte_identity", "feature_barcode", "fixed")
I5_FEATURE = feature("sample_index_i5", "sample_index", "unknown")
I7_FEATURE = feature("sample_index_i7", "sample_index", "unknown")

# Supplementary Data 1, 'Barcode seq multiplexing' and 'Round 1/2 PCR' rows.
MQ_LBO = "ATACCGCTCTCGGGACGACGGCAGTCTATACCCCGTATCGCCGAAGGTTGTCGTCCC"   # /5Biosg/ 5'
MQ_SRO_STEM = "CGTCGTCCCGAGAGTAGC"
MQ_BARCODE_1 = "AGTCTGAC"
SRO_P5_HANDLE = "AGATCGGAAGAGCGTCGTGTAG"
ROUND1_REVERSE_P5 = "ACACTCTTTCCCTACACGACGCTCTTCCGATC"
ROUND1_FORWARD_HANDLE = "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT"
ROUND1_FORWARD_MQ = ROUND1_FORWARD_HANDLE + MQ_SRO_STEM
ROUND2_I5_3PRIME = "ACACTCTTTCCCTACACGACG"
ROUND2_I7_3PRIME = "GTGACTGGAGTTCAGACGTG"
N_DRAWN = 6   # source: N5-7

# LBO bases 7-20 pair with the SRO 5' 14 nt (computed below by Scene.anneal).
LBO_PAIRED = MQ_LBO[6:20]


def lbo_segments():
    return [Segment("LBO 5' end", MQ_LBO[:6]),
            Segment("LBO stem", LBO_PAIRED),
            Segment("LBO ligand-binding/switch region", MQ_LBO[20:])]


def sro_segments():
    return [Segment("SRO stem", MQ_SRO_STEM[:14]),
            Segment("SRO stem tail", MQ_SRO_STEM[14:]),
            Segment("MQ barcode 1", MQ_BARCODE_1, "cbc", feature=ANALYTE_BARCODE),
            Segment("N5-7 diversity bases", "N" * N_DRAWN, placeholder=True),
            Segment("P5-side PCR handle", SRO_P5_HANDLE, "r1")]


def sensor_scene():
    sc = Scene()
    sc.strand("LBO", lbo_segments(), label="5'-biotin LBO", mod5="biotin")
    sc.anneal("SRO", sro_segments(), to="LBO", pair=("SRO stem", "LBO stem"), label="barcode SRO",
              unpaired=("SRO stem tail", "MQ barcode 1", "N5-7 diversity bases", "P5-side PCR handle"))
    return sc


SRO = Construct(sro_segments(), name="MQ barcode 1 SRO")

REVERSE_P5 = Construct([Segment("Reverse P5 primer", ROUND1_REVERSE_P5, "r1")], "Reverse P5 primer")
FORWARD_MQ = Construct([
    Segment("Partial Read 2 handle", ROUND1_FORWARD_HANDLE, "r2"),
    Segment("MQ binding stem", MQ_SRO_STEM),
], "Forward MQ primer")
I5_PRIMER = Construct([
    Segment("P5", il.P5, "p5"),
    Segment("i5 index", "N" * 8, "cbc", placeholder=True, inferred=True, feature=I5_FEATURE),
    Segment("i5 landing arm", ROUND2_I5_3PRIME, "r1"),
], "Forward i5 primer")
I7_PRIMER = Construct([
    Segment("P7", il.P7, "p7"),
    Segment("i7 index", "N" * 8, "cbc", placeholder=True, inferred=True, feature=I7_FEATURE),
    Segment("i7 landing arm", ROUND2_I7_3PRIME, "r2"),
], "Reverse i7 primer")

FIRST_COPY = PrimerExtension(SRO, REVERSE_P5, len(SRO_P5_HANDLE) - 1,
                             "Supplementary Data 1 puts the first copied A immediately 5′ of the paired footprint.")
P5_COPY = FIRST_COPY.product("Reverse P5 copy of the SRO")
SECOND_COPY = PrimerExtension(P5_COPY, FORWARD_MQ, len(MQ_SRO_STEM),
                              "Forward MQ pairs to the copied SRO stem and contributes its Read 2 handle.")
MQ_COPY = SECOND_COPY.product("Forward MQ copy with the new partial handle")
COMPLETE_COPY = PrimerExtension(MQ_COPY, REVERSE_P5, len(REVERSE_P5),
                                "The full Reverse P5 site is now present on the other strand.")
ROUND1_LIBRARY = COMPLETE_COPY.product("Round-1 duplex with partial handles")
ROUND1_GEOMETRY = PCRGeometry.exact(
    ROUND1_LIBRARY, PCRPrimer("Reverse P5", REVERSE_P5.top()),
    PCRPrimer("Forward MQ", FORWARD_MQ.top()),
    statement="Both full primer sites are present after the partial handles are copied.")
ROUND2_GEOMETRY = PCRGeometry.exact(
    ROUND1_LIBRARY, PCRPrimer("Forward i5", I5_PRIMER.top(), len(ROUND2_I5_3PRIME)),
    PCRPrimer("Reverse i7", I7_PRIMER.top(), len(ROUND2_I7_3PRIME)),
    statement="The published 3′ arms land on the round-1 duplex. The symbolic index windows lie in 5′ tails.")
FINAL_LIBRARY = pcr_product(ROUND2_GEOMETRY, I5_PRIMER, I7_PRIMER,
                            name="smol-seq MQ barcode-1 library", whole_placeholders=True)

SEQ_PRIMERS = sp.standard_primers(FINAL_LIBRARY, ("Read 1",))
if problems := sp.verify(FINAL_LIBRARY, SEQ_PRIMERS, required_roles=("Read 1",)):
    raise ValueError("smol-seq final library: " + "; ".join(problems))


def single_strand(reference):
    scene = Scene()
    scene.strand("copy", list(reference), label=reference.name)
    return scene


FINAL_CAPTION = ("INFERRED — 8-nt i5/i7 windows drawn; index lengths are not stated. MQ barcode-1 amplicon: "
                 "Read 1 crosses the N5–7 diversity bases, then the 8-nt analyte barcode and the MQ stem.")
SEQUENCING_INTRO = ("MiSeq reported 50-base single-end reads. Read 1 supplies the analyte barcode: the "
                    "analysis counts released and heat-recovered reporters separately and normalizes "
                    "both with spike-ins. The TruSeq Read 1 placement is inferred from the library "
                    "site. Index-read acquisition remains unassigned.")


def oligos():
    return (
        f"<p>Supplementary Data 1, mefloquine LBO (5′→3′): /5Biosg/{MQ_LBO}</p>",
        f"<p>Supplementary Data 1, mefloquine barcode 1 SRO (5′→3′): {MQ_SRO_STEM} <cbc>{MQ_BARCODE_1}</cbc> N5-7 {SRO_P5_HANDLE}</p>",
        f"<p>Round 1: Reverse P5 primer {ROUND1_REVERSE_P5}; Forward MQ primer {ROUND1_FORWARD_HANDLE} {MQ_SRO_STEM}</p>",
        f"<p>Round 2: Forward i5 primer {il.P5} [i5 index] {ROUND2_I5_3PRIME}; Reverse i7 primer {il.P7} [i7 index] {ROUND2_I7_3PRIME}</p>",
    )


def _library_prep(graph, sample, prefix, label, pcr1_cycles, primers):
    rev1, fwd1, rev2i5, rev2i7, pol = primers
    kit = graph.input(prefix + "_oligo_cleanup", "Monarch PCR & DNA cleanup kit (oligonucleotide protocol)",
                      MaterialKind.SELECTION)
    clean = graph.product(prefix + "_clean", f"purified {label} SRO pool with spike-ins", MaterialKind.MOLECULAR,
                          state=single_strand(SRO), chemical_state=SRO)
    w0 = graph.product(prefix + "_oligo_cleanup_waste", "column flow-through and washes", MaterialKind.WASTE)
    graph.react(prefix + "_purify", f"Pool replicates, add spike-in controls and purify the {label} single-stranded SROs",
                StepKind.CLEANUP, ((sample, InputRole.TEMPLATE), (kit, InputRole.SELECTION)), (clean, w0))
    graph.discard(w0, "column flow-through and washes")
    first = graph.product(prefix + "_first_copy", "Reverse P5 copy", MaterialKind.MOLECULAR,
                          state=single_strand(P5_COPY), chemical_state=P5_COPY)
    graph.react(prefix + "_extend_p5", "Copy the released SRO from its Reverse P5 site",
                StepKind.EXTENSION, ((clean, InputRole.TEMPLATE), (rev1, InputRole.STRUCTURAL),
                                     (pol, InputRole.CATALYST)), (first,), geometry=FIRST_COPY)
    second = graph.product(prefix + "_second_copy", "Forward MQ copy with the partial handle", MaterialKind.MOLECULAR,
                           state=single_strand(MQ_COPY), chemical_state=MQ_COPY)
    graph.react(prefix + "_extend_mq", "Copy from the newly available MQ stem site",
                StepKind.EXTENSION, ((first, InputRole.TEMPLATE), (fwd1, InputRole.STRUCTURAL),
                                     (pol, InputRole.CATALYST)), (second,), geometry=SECOND_COPY)
    seed = graph.product(prefix + "_round1_seed", "Duplex carrying both round-1 partial handles",
                         MaterialKind.MOLECULAR, state=ROUND1_LIBRARY)
    graph.react(prefix + "_complete_round1", "Copy the partial handle onto the opposite strand",
                StepKind.EXTENSION, ((second, InputRole.TEMPLATE), (rev1, InputRole.STRUCTURAL),
                                     (pol, InputRole.CATALYST)), (seed,), geometry=COMPLETE_COPY)
    r1 = graph.product(prefix + "_round1", f"{label} round-1 product with partial P5/P7 handles",
                       MaterialKind.MOLECULAR, state=ROUND1_LIBRARY)
    graph.react(prefix + "_pcr1", f"Accumulate partial-handle duplexes in the same round-1 program ({pcr1_cycles} cycles total)",
                StepKind.PCR, ((seed, InputRole.TEMPLATE), (rev1, InputRole.STRUCTURAL),
                               (fwd1, InputRole.STRUCTURAL), (pol, InputRole.CATALYST)),
                (r1,), geometry=ROUND1_GEOMETRY)
    kit2 = graph.input(prefix + "_pcr_cleanup", "Monarch PCR & DNA cleanup kit (PCR protocol); 1:5 dilution",
                       MaterialKind.SELECTION)
    r1c = graph.product(prefix + "_round1_clean", f"purified {label} round-1 product", MaterialKind.MOLECULAR,
                        state=r1.state)
    w1 = graph.product(prefix + "_pcr_cleanup_waste", "primers and flow-through", MaterialKind.WASTE)
    graph.react(prefix + "_pcr1_cleanup", "Clean up round-1 PCR and dilute 1:5", StepKind.CLEANUP,
                ((r1, InputRole.TEMPLATE), (kit2, InputRole.SELECTION)), (r1c, w1))
    graph.discard(w1, "column flow-through and washes")
    r2 = graph.product(prefix + "_round2", f"{label} dual-indexed library", MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
    graph.react(prefix + "_pcr2", "Round-2 PCR adds i5/i7 indices and complete P5/P7 (100 µL, 8 cycles)", StepKind.PCR,
                ((r1c, InputRole.TEMPLATE), (rev2i5, InputRole.STRUCTURAL), (rev2i7, InputRole.STRUCTURAL),
                 (pol, InputRole.CATALYST)), (r2,),
                geometry=ROUND2_GEOMETRY)
    kit3 = graph.input(prefix + "_size_select", "Monarch PCR cleanup then NucleoMag NGS beads at 1.2×",
                       MaterialKind.SELECTION)
    lib = graph.product(prefix + "_library", f"{label} sequencing library", MaterialKind.LIBRARY, state=FINAL_LIBRARY)
    w2 = graph.product(prefix + "_size_select_waste", "small fragments in the bead supernatant", MaterialKind.WASTE)
    graph.react(prefix + "_cleanup", "Clean up and size-select (NucleoMag 1.2× bead:sample)", StepKind.SELECTION,
                ((r2, InputRole.TEMPLATE), (kit3, InputRole.SELECTION)), (lib, w2))
    graph.discard(w2, "bead supernatant and washes")
    graph.sequence(lib, SequencingPlan(library=lib.state, primers=tuple(SEQ_PRIMERS),
                                       acquired_roles=("Read 1",), read_lengths={"Read 1": 50},
                                       read_uses={"Read 1": "extract"},
                                       unassigned_roles=("Index 1 (i7)", "Index 2 (i5)")))
    return [prefix + x for x in ("_oligo_cleanup", "_clean", "_oligo_cleanup_waste", "_purify", "_extend_p5", "_extend_mq", "_complete_round1", "_round1", "_pcr1",
                                 "_pcr_cleanup", "_round1_clean", "_pcr_cleanup_waste", "_pcr1_cleanup", "_round2",
                                 "_pcr2", "_size_select", "_library", "_size_select_waste", "_cleanup")]


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    lbo = graph.input("lbo", "5′-biotin mefloquine LBO (25 pmol)", MaterialKind.OLIGO, state=MQ_LBO,
                      source="Supplementary Data 1", primary=True)
    sro = graph.input("sro", "mefloquine barcode-1 SRO (125 pmol)", MaterialKind.OLIGO, chemical_state=SRO,
                      source="Supplementary Data 1")
    rows = tuple(sensor_scene().rows())
    duplex = graph.product("ssa", "LBO:SRO barcode SSA", MaterialKind.MOLECULAR, state=rows)
    graph.react("anneal", "Anneal LBO and SRO (95°C 5 min, slow cool to 25°C)", StepKind.HYBRIDIZATION,
                ((lbo, InputRole.TEMPLATE), (sro, InputRole.STRUCTURAL)), (duplex,))
    beads = graph.input("streptavidin_beads", "Dynabeads MyOne Streptavidin C1 (5 µL per sample)", MaterialKind.SELECTION)
    immobilized = graph.product("immobilized_ssa", "Bead-immobilized barcode SSA",
                                 MaterialKind.MOLECULAR, state=rows)
    excess = graph.product("excess_sro", "Unbound material at immobilization",
                            MaterialKind.MOLECULAR)
    graph.react("immobilize", "Bind the annealed sensor to streptavidin beads",
                StepKind.AFFINITY_CAPTURE,
                ((duplex, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (immobilized, excess))
    buffer = graph.input("sensor_wash_buffer", "Ligand-binding assay buffer", MaterialKind.SELECTION)
    washed = graph.product("initially_washed_ssa", "Immobilized sensor after the first two washes",
                            MaterialKind.MOLECULAR, state=rows)
    wash1 = graph.product("initial_sensor_washes", "Unbound material and first two wash fractions",
                           MaterialKind.WASTE)
    graph.react("wash_sensor", "Wash the immobilized sensors twice", StepKind.CLEANUP,
                ((immobilized, InputRole.TEMPLATE), (excess, InputRole.TEMPLATE),
                 (buffer, InputRole.SELECTION)), (washed, wash1), changes_molecule=False)
    graph.discard(wash1, "Physical wash and unbound fractions.")
    incubation = graph.input("sensor_incubation", "Resuspend in binding buffer for the 45-minute preincubation",
                              MaterialKind.CONDITION)
    incubated = graph.product("preincubated_ssa", "Immobilized sensor mixture after preincubation",
                               MaterialKind.MOLECULAR, state=rows)
    graph.react("preincubate_sensor", "Preincubate the resuspended sensors in binding buffer",
                StepKind.GENERIC, ((washed, InputRole.TEMPLATE), (incubation, InputRole.CONDITION)),
                (incubated,), changes_molecule=False)
    bound = graph.product("bead_ssa", "Washed bead-immobilized barcode SSA",
                          MaterialKind.MOLECULAR, state=rows)
    wash2 = graph.product("final_sensor_wash", "Final wash before ligand addition", MaterialKind.WASTE)
    graph.react("wash_preincubated_sensor", "Wash the sensors once before adding ligand",
                StepKind.CLEANUP, ((incubated, InputRole.TEMPLATE), (buffer, InputRole.SELECTION)),
                (bound, wash2), changes_molecule=False)
    graph.discard(wash2, "Physical wash fraction.")
    ligand = graph.input("ligand", "sample: 125 µM ATP, 30 µM MQ, 25 µM PQ or PBS buffer", MaterialKind.BIOLOGICAL,
                         state=molecule("small-molecule sample", (role("cognate ligand"),)))
    released = graph.product("released", "'released' sample: SROs displaced into the supernatant", MaterialKind.MOLECULAR,
                             state=single_strand(SRO), chemical_state=SRO)
    retained = graph.product("retained", "beads with SROs still paired to unswitched LBOs", MaterialKind.MOLECULAR, state=rows)
    graph.react("release", "Ligand binding (45 min, rotator) folds the LBO stem-loop and displaces the SRO; collect supernatant",
                StepKind.BINDING, ((bound, InputRole.TEMPLATE), (ligand, InputRole.ANALYTE)), (released, retained))
    heat = graph.input("strand_separation", "Mg-free strand separation buffer, 95°C", MaterialKind.CONDITION)
    boiled = graph.product("boiled", "'boiled' sample: SROs heat-released from the beads", MaterialKind.MOLECULAR,
                           state=single_strand(SRO), chemical_state=SRO)
    spent = graph.product("spent_beads", "beads carrying biotin-LBO", MaterialKind.WASTE)
    graph.react("boil", "Boil off the remaining SROs to measure total sensor (percentage release)",
                StepKind.THERMAL_TREATMENT, ((retained, InputRole.TEMPLATE), (heat, InputRole.CONDITION)), (boiled, spent))
    graph.discard(spent, "magnetically retained; the supernatant is collected")
    rev1 = graph.input("round1_reverse_p5", "Round-1 Reverse P5 primer", MaterialKind.OLIGO,
                       state=REVERSE_P5, source="Supplementary Data 1")
    fwd1 = graph.input("round1_forward_mq", "Round-1 Forward MQ primer", MaterialKind.OLIGO,
                       state=FORWARD_MQ, source="Supplementary Data 1")
    i5 = graph.input("round2_i5", "Round-2 Forward i5 primer (index value selected per library)", MaterialKind.OLIGO, state=I5_PRIMER,
                     source="Supplementary Data 1")
    i7 = graph.input("round2_i7", "Round-2 Reverse i7 primer (index value selected per library)", MaterialKind.OLIGO, state=I7_PRIMER,
                     source="Supplementary Data 1")
    pol = graph.input("pcr_polymerase", "PCR polymerase (not named in Methods)", MaterialKind.CATALYST)
    primers = (rev1, fwd1, i5, i7, pol)
    scope = ["lbo", "sro", "anneal", "ssa", "streptavidin_beads", "immobilize", "sensor_wash_buffer", "wash_sensor",
             "sensor_incubation", "preincubate_sensor", "wash_preincubated_sensor", "bead_ssa", "excess_sro",
             "ligand", "release", "released", "retained", "strand_separation", "boil", "boiled", "spent_beads",
             "round1_reverse_p5", "round1_forward_mq", "round2_i5", "round2_i7", "pcr_polymerase"]
    scope += _library_prep(graph, released, "rel", "released", 14, primers)
    scope += _library_prep(graph, boiled, "boil", "boiled", 11, primers)
    graph.declare_reviewed_scope(scope, SOURCE)
    return graph.require_publishable()
