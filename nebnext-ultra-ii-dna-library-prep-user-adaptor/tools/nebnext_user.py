"""NEBNext Ultra II DNA library prep with the E7600 USER-cleavable adaptor."""
from __future__ import annotations
from dataclasses import replace
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import illumina as il
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from dumbbell import Dumbbell, OpenedDumbbell
from endprep import blunt_duplex_scene, dA_tailed_scene, repair_and_dA_tail
from adapter_ligation import reported_adapter_end
from pcr import PCRStrandContact, StrandPCRGeometry
from protocol_graph import (AnnotationSlot, DetailView, Disposition, Highlight, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, StepKind, Terminal)
from topology import HairpinTopology

TITLE = "NEBNext Ultra II DNA Library Prep — USER-cleavable adaptor"
SOURCE = "Commercial authority: NEBNext Ultra II DNA Library Prep E7645/E7103 manual v7.0_9/22 and E7600 Dual Index Primers Set 1 manual v6.0_6/24."


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    return Segment(name=name, top=top, tag=tag, **kw)


INSERT = Construct([seg("DNA insert", "X" * 42, placeholder=True)], name="fragmented DNA")
END_PREP = repair_and_dA_tail(INSERT, inferred=True)
HAIRPIN = il.NEBNEXT_HAIRPIN_MODEL
HAIRPIN_TOPOLOGY = HairpinTopology(
    "NEBNext E7600 USER adaptor",
    HAIRPIN.sequence,
    first_stem_start=0,
    second_stem_start=(len(HAIRPIN.sequence)
                       - HAIRPIN.overhang_3_len - HAIRPIN.stem_len),
    stem_length=HAIRPIN.stem_len,
)
OPENED = il.NEBNEXT_USER_OPENED
PRE_USER = Dumbbell(INSERT, HAIRPIN.sequence, HAIRPIN.sequence,
                     name="hairpin-ligated NEBNext intermediate",
                     left_stem_length=HAIRPIN.stem_len,
                     right_stem_length=HAIRPIN.stem_len)
OPENED_LIBRARY = OpenedDumbbell(PRE_USER, OPENED, OPENED,
                                name="USER-opened adaptor library molecules")
I5_NAME, I7_NAME = "i501", "i701"
I5 = il.NEBNEXT_I5_SET1[I5_NAME]
I7_IN_OLIGO = il.NEBNEXT_I7_SET1[I7_NAME]
I7_READ = revcomp(I7_IN_OLIGO)
END_PREP_TIMES = ((20, 30), (65, 30))
LIGATION = (20, 15)
USER = (37, 15)
MINIMUM_PCR_CYCLES = 3
PCR_CYCLES = (3, 15)   # E7103/E7645 v7.0_9/22 Step 4.1.3 and Tables 4.1/4.2


def _cleanup(graph, reviewed, ident, label, material, beads_label, waste_text,
             kept_label, *, kind=MaterialKind.MOLECULAR):
    """A manual-specified SPRIselect / NEBNext Sample Purification Bead cleanup."""
    beads = graph.input(ident + "_beads", beads_label, MaterialKind.SELECTION)
    kept = graph.product(ident + "_kept", kept_label, kind, state=material.state)
    waste = graph.product(ident + "_waste", waste_text, MaterialKind.WASTE)
    graph.react(ident, label, StepKind.CLEANUP,
                ((material, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (kept, waste), changes_molecule=False)
    graph.discard(waste, "bead supernatant removed on the magnet")
    reviewed.extend((beads.id, ident, kept.id, waste.id))
    return kept


def hairpin_oligo() -> Construct:
    p = il.NEBNEXT_HAIRPIN_DU_POS
    n = HAIRPIN.stem_len
    end = len(HAIRPIN.sequence) - HAIRPIN.overhang_3_len
    return Construct([
        seg("5-prime stem", HAIRPIN.sequence[:n], "r2"),
        seg("Read-2-side loop", HAIRPIN.sequence[n:p], "r2"),
        seg("dU", HAIRPIN.sequence[p:p + 1], "w1"),
        seg("Read-1-side loop", HAIRPIN.sequence[p + 1:end - n], "r1"),
        seg("3-prime stem", HAIRPIN.sequence[end - n:end], "r1"),
        seg("3-prime dT", HAIRPIN.overhang_3, None),
    ], name="NEBNext Adaptor for Illumina")


def i5_primer() -> Construct:
    return Construct([seg("P5", il.P5, "p5"), seg("i501", I5, "cbc",
        feature=feature("sample_i5", "sample_index", "whitelist", whitelist="NEBNext index set 1")),
        seg("Read 1 arm", il.TRUSEQ_READ1, "r1")], name="NEBNext i501; terminal *T")


def i7_primer() -> Construct:
    return Construct([seg("P7", il.P7, "p7"), seg("i701", I7_IN_OLIGO, "cbc",
        feature=feature("sample_i7", "sample_index", "whitelist", whitelist="NEBNext index set 1")),
        seg("Read 2 arm", il.TRUSEQ_READ2, "r2")], name="NEBNext i701; terminal *T")


def indexing_contacts(opened: OpenedDumbbell = OPENED_LIBRARY) -> Scene:
    """Check contacts on a USER-opened strand and its inferred copy."""
    target = END_PREP.three_prime_overhang + opened.right.left_arm
    p7, index, arm = i7_primer().segments
    contact = arm.top[-len(target):]
    scene = Scene()
    scene.strand("USER-opened strand", [
        *opened.closed.insert,
        seg("insert dA + USER-opened Read 2 arm", target, "r2"),
    ])
    scene.anneal("i701", [
        p7, index, seg("unpaired Read 2 extension", arm.top[:-len(target)], "r2"),
        seg("terminal junction contact", contact, "r2"),
    ], to="USER-opened strand", pair=("terminal junction contact", "insert dA + USER-opened Read 2 arm"), unpaired=("P7", "i701", "unpaired Read 2 extension"))
    p5, index, arm = i5_primer().segments
    scene.strand("Copied arm", [
        seg("copied Read 1 arm", revcomp(opened.left.right_arm), "r1", inferred=True),
    ], label="INFERRED copy of opposite opened arm")
    scene.anneal("i501", [p5, index, arm], to="Copied arm",
                 pair=("Read 1 arm", "copied Read 1 arm"), unpaired=("P5", "i501"))
    return scene


def final_library() -> Construct:
    lib = Construct([
        seg("P5", il.P5, "p5"),
        seg("i5", I5, "cbc", feature=feature("sample_i5", "sample_index", "whitelist", whitelist="NEBNext index set 1")),
        seg("Read 1 arm", il.TRUSEQ_READ1, "r1"),
        seg("insert", "X" * 42, placeholder=True),
        seg("dA junction", "A"),
        seg("Index 1 / Read 2 arm", il.INDEX1_PRIMER, "r2"),
        seg("i7 reverse complement", I7_READ, "cbc", feature=feature("sample_i7", "sample_index", "whitelist", whitelist="NEBNext index set 1")),
        seg("P7 reverse complement", il.P7_RC, "p7"),
    ], name="PCR-completed NEBNext library")
    problems = sp.verify(lib, sequencing_primers())
    if problems:
        raise ValueError("invalid NEBNext final library: " + "; ".join(problems))
    return lib


def sequencing_primers() -> tuple[sp.SeqPrimer, ...]:
    return (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["I2"], sp.TRUSEQ["R2"])


def end_prep_scene():
    scene = dA_tailed_scene(END_PREP)
    scene.note("top", "Unknown insert sequence and length; 5′ phosphates inferred from the ligation-ready class.")
    return scene


def protocol_graph():
    graph=ProtocolGraph(TITLE,authority=SOURCE)
    dna=graph.input("fragmented_dna","fragmented double-stranded DNA",MaterialKind.MOLECULAR,
                    state=INSERT,primary=True)
    reviewed=[]
    end_buffer=graph.input("endprep_buffer","NEBNext Ultra II End Prep Reaction Buffer",MaterialKind.CONDITION)
    repair_mix=graph.input("repair_mix","NEBNext Ultra II End Prep Enzyme Mix (composition not printed)",MaterialKind.CATALYST)
    blunt = blunt_duplex_scene(INSERT, label="INFERRED — blunt repair class before dA addition")
    blunt.note("top", "Schematic insert width; intermediate 5′ chemistry and exact timing unassigned.")
    endprep_source = "NEB E7103/E7645 v7.0_9/22, §§1.2–1.3, one combined End Prep mixture"
    tailed = graph.product("tailed_dna", "dA-tailed DNA", MaterialKind.MOLECULAR,
                           state=end_prep_scene())
    graph.react("end_repair", "Repair and A-tail the DNA in the combined End Prep program",
                StepKind.END_REPAIR,
                ((dna, InputRole.TEMPLATE), (end_buffer, InputRole.CONDITION),
                 (repair_mix, InputRole.CATALYST)), (tailed,), source=endprep_source)
    graph.annotate(DetailView(
        "end_repair", "INFERRED — blunt duplex before dA addition",
        "The blunt DNA is a molecular intermediate in the same End Prep mixture. "
        "The 20 °C and 65 °C incubations use a single reagent addition.",
        state=blunt))
    adaptor=graph.input("hairpin_adaptor","E7600 USER-cleavable hairpin adaptor",
                        MaterialKind.ADAPTER,state=hairpin_oligo())
    enhancer=graph.input("ligation_enhancer","NEBNext Ligation Enhancer",MaterialKind.CONDITION)
    ligase=graph.input("dna_ligase","NEBNext Ultra II Ligation Master Mix",MaterialKind.CATALYST)
    *retained_insert, retained_a = tailed.state.strands["top"].segs
    printed_donor = adaptor.state.top()
    retained_dumbbell = replace(PRE_USER, insert=Construct(retained_insert, name=INSERT.name),
                                left_adapter=printed_donor, right_adapter=printed_donor,
                                insert_overhang=retained_a.top, adapter_overhang=printed_donor[-1])
    closed=graph.product("closed_dumbbell","hairpin-ligated closed intermediate",
                         MaterialKind.MOLECULAR,state=retained_dumbbell)
    graph.react("hairpin_ligation","Ligate one hairpin adaptor to each dA-tailed end (20 °C 15 min)",
                StepKind.LIGATION,
                ((tailed,InputRole.TEMPLATE),(adaptor,InputRole.STRUCTURAL),
                 (enhancer,InputRole.CONDITION),(ligase,InputRole.CATALYST)),(closed,),
                geometry=reported_adapter_end(
                    "E7600 hairpin adaptor", kind="cohesive", polarity="3-prime",
                    terminal_sequence=printed_donor[-1], body_sequence=printed_donor[:-1],
                    substrate_scenes=(tailed.state,),
                    statement="E7600 v6.0_6/24 p.3 prints the full hairpin oligo with a terminal phosphorothioate-protected 3-prime T; the source-known fold and dA-tailed substrate determine the cohesive junction."))
    donor_stem = adaptor.state.segments[0]
    donor_dt = adaptor.state.segments[-1]
    sealed_window = Scene()
    sealed_window.strand("insert–adapter strand", [*retained_insert, retained_a, donor_stem],
                         label="Sealed 3′ dA to 5′ E7600 stem")
    sealed_window.anneal("opposite strand",
                         [adaptor.state.segments[-2], donor_dt, *complement_segments(retained_insert)],
                         to="insert–adapter strand", pair=(donor_dt.name, retained_a.name),
                         label="Opposing adapter dT paired to insert dA")
    sealed_window.junction("insert–adapter strand", retained_a.name, donor_stem.name,
                           "Insert 3′ dA to adapter 5′ stem")
    graph.annotate(DetailView("hairpin_ligation", "Local E7600 seal",
                               "The retained dA pairs with the printed donor dT. The ligated "
                               "strand continues into the printed 5′ stem; the distal dU loop "
                               "is outside this local product window.", state=sealed_window))
    user=graph.input("user_enzyme","USER Enzyme (UDG plus Endo VIII), 3 µl added to the ligation mixture",
                     MaterialKind.CATALYST)
    opened=graph.product("opened_adaptor","USER-opened adaptor library molecules in the cleavage mixture",
                         MaterialKind.MOLECULAR,state=replace(OPENED_LIBRARY, closed=closed.state))
    graph.react("user_open","Remove dU and cleave both hairpin loops (37 °C 15 min)",StepKind.DIGESTION,
                ((closed,InputRole.TEMPLATE),(user,InputRole.CATALYST)),(opened,),
                source="NEB E7103/E7645 v7.0_9/22, §§2.5–2.6 and 3B",
                reason="The opened molecules and cleavage products remain in one mixture until bead cleanup.")
    opened=_cleanup(graph,reviewed,"ligation_cleanup","Clean up the ligation without size selection (0.9X beads; input ≤ 50 ng, Section 3B)",
                    opened,"0.9X SPRIselect or NEBNext Sample Purification Beads",
                    "ligation supernatant (excess adaptor, reagents, small fragments)",
                    "purified USER-opened adaptor-ligated DNA")
    denaturation_source = "NEB E7103/E7645 v7.0_9/22, §4 PCR Enrichment"
    heat = graph.input("initial_pcr_heat", "Initial PCR denaturation at 98 °C for 30 s",
                       MaterialKind.CONDITION, source=denaturation_source)
    opened_structure = opened.state
    insert = opened_structure.closed.insert
    strand_view = Scene()
    for name, left, payload, right in (
        ("opened upper strand", opened_structure.left, insert, opened_structure.right),
        ("opened lower strand", opened_structure.right, complement_segments(tuple(insert)),
         opened_structure.left),
    ):
        strand_view.strand(
            name, [seg("5′ adapter arm", left.right_arm, "r1"), *payload,
                   seg("insert dA", opened_structure.closed.insert_overhang),
                   seg("3′ adapter arm", right.left_arm, "r2")],
            label="Strand released from a USER-opened adapter molecule")
    separated = graph.product("denatured_opened_adaptor",
                              "Opened adapter strands after initial heat denaturation",
                              MaterialKind.MOLECULAR, state=strand_view, inferred=True,
                              source=denaturation_source)
    i5=graph.input("i5_primer","NEBNext i501 PCR primer",MaterialKind.OLIGO,state=i5_primer())
    i7=graph.input("i7_primer","NEBNext i701 PCR primer",MaterialKind.OLIGO,state=i7_primer())
    polymerase=graph.input("pcr_polymerase","NEBNext Ultra II Q5 Master Mix",MaterialKind.CATALYST)
    retained_i5 = graph.product("retained_i5", i5.label, i5.kind, state=i5.state)
    retained_i7 = graph.product("retained_i7", i7.label, i7.kind, state=i7.state)
    retained_polymerase = graph.product("retained_pcr_polymerase", polymerase.label, polymerase.kind)
    graph.react("denature_opened_adaptor", "Separate the USER-opened strands before PCR cycling",
                StepKind.THERMAL_TREATMENT,
                ((opened, InputRole.TEMPLATE), (heat, InputRole.CONDITION),
                 (i5, InputRole.STRUCTURAL), (i7, InputRole.STRUCTURAL),
                 (polymerase, InputRole.CATALYST)),
                (separated, retained_i5, retained_i7, retained_polymerase),
                changes_molecule=False, source=denaturation_source)
    graph.declare_reviewed_scope((heat.id, "denature_opened_adaptor"), denaturation_source)
    final=final_library()
    amplified=graph.product("amplified","PCR-amplified dual-index library",MaterialKind.MOLECULAR,state=final)
    graph.react("index_pcr","Complete the opened adaptor and install dual indexes (3–15 cycles 98 °C 10 s / 65 °C 75 s; 65 °C 5 min)",
                StepKind.PCR,
                ((separated,InputRole.TEMPLATE),(retained_i5,InputRole.STRUCTURAL),
                 (retained_i7,InputRole.STRUCTURAL),(retained_polymerase,InputRole.CATALYST)),(amplified,),
                geometry=StrandPCRGeometry(
                    separated.state,
                    (PCRStrandContact("opened upper strand", retained_i7.id, retained_i7.state,
                                      len(opened_structure.right.left_arm)
                                      + len(opened_structure.closed.insert_overhang)),),
                    "The i701 contact spans the retained opened adapter arm and insert dA. "
                    "The i501 reference requires a copied arm; full founding-cycle geometry remains open."),
                source=SOURCE)
    graph.annotate(DetailView("index_pcr", "INFERRED — native-arm and copied-arm contacts",
                              "i701 crosses the dA junction on the representative opened strand. "
                              "The i501 reference requires a copy of the opposite opened arm.",
                              state=indexing_contacts(opened.state)))
    library=_cleanup(graph,reviewed,"pcr_cleanup","Clean up the PCR reaction (0.9X beads, elute 0.1X TE)",
                     amplified,"0.9X SPRIselect or NEBNext Sample Purification Beads",
                     "PCR supernatant (primers and small products)",final.name,
                     kind=MaterialKind.LIBRARY)
    qc_source = "NEB E7103/E7645 manual v7.0_9/22, §5.12"
    aliquot = graph.product("bioanalyzer_sample", "Library sample for Bioanalyzer sizing",
                            MaterialKind.QC, state=library.state)
    sequencing_stock = graph.product("library_after_qc", "Library retained for sequencing",
                                     MaterialKind.LIBRARY, state=library.state)
    graph.react("allocate_bioanalyzer_qc", "Sample the library to check its size distribution",
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (aliquot, sequencing_stock),
                changes_molecule=False, source=qc_source)
    analyzer = graph.input("bioanalyzer_assay", "Agilent High Sensitivity DNA chip",
                           MaterialKind.CONDITION, source=qc_source)
    profile = graph.product("bioanalyzer_profile", "Measured library size distribution",
                            MaterialKind.QC)
    graph.react("measure_bioanalyzer_qc", "Measure the size distribution of the analytical aliquot",
                StepKind.GENERIC, ((aliquot, InputRole.TEMPLATE), (analyzer, InputRole.CONDITION)),
                (profile,), changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(profile.id, Disposition.QC,
                                 "A dilution can be prepared from the analytical sample if needed."))
    graph.declare_reviewed_scope(("allocate_bioanalyzer_qc", sequencing_stock.id,
                                  analyzer.id, "measure_bioanalyzer_qc"), qc_source)
    graph.sequence(sequencing_stock, SequencingPlan(
        library=sequencing_stock.state, primers=sequencing_primers(), acquisition="unspecified",
        limitation="The E7103/E7645 preparation guide supplies Illumina library compatibility. "
                   "The E7600 i501 and i701 windows specify the physical dual-index example. "
                   "Primer contacts are a compatibility reference. The guides do not assign an "
                   "executed run, acquired roles or cycle counts."))
    graph.annotate(Highlight("ligation_cleanup","Input-dependent cleanup branch",
        "E7103/E7645 v7.0_9/22 Section 3: inputs > 50 ng use double-sided size selection "
        "(about 0.4X beads, keep the supernatant, then 0.2X more beads, keep the beads) instead of "
        "this 0.9X cleanup. Either branch acts on the USER-treated ligation (96.5 µl); only the "
        "≤ 50 ng 0.9X branch is drawn."))
    graph.annotate(Highlight("index_pcr","Why at least three PCR cycles",
        "The manual states that NEBNext adaptors have a truncated design and require a minimum of "
        "3 amplification cycles to add the complete adaptor sequences (Tables 4.1/4.2 footnotes). "
        "Recommended cycles range from 3 (≥ 100 ng) to 15 (0.5 ng, target-enrichment yield)."))
    graph.declare_reviewed_scope(("fragmented_dna","repair_mix","end_repair",
      "hairpin_adaptor","dna_ligase","hairpin_ligation",
      "user_enzyme","user_open","i5_primer","i7_primer","pcr_polymerase",
      "index_pcr","endprep_buffer","ligation_enhancer",*reviewed),SOURCE)
    return graph.require_publishable()
