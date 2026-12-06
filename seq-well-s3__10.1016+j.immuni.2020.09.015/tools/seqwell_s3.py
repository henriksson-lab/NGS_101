"""Molecular construct model for Seq-Well S3 (Hughes et al., 2020)."""
from __future__ import annotations

import illumina as il
import nextera as nx
import rt
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature, iupac_complement, revcomp
from assembly_geometry import pcr_product
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (DetailView, Disposition, Terminal, AnnotationSlot, Highlight, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind)

CELL_BARCODE = feature("cell_barcode", "cell_barcode", "random")
UMI_FEATURE = feature("umi", "umi", "random")
I7_FEATURE = feature("sample_index_i7", "sample_index", "whitelist",
                     whitelist="Nextera N700 index set; selected member not specified")
FEATURES = {"cell barcode": CELL_BARCODE, "UMI": UMI_FEATURE,
            "i7 index read": I7_FEATURE}


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    kw.setdefault("feature", FEATURES.get(name))
    return Segment(name=name, top=top, tag=tag, **kw)


BEAD_PREFIX = "T" * 7
BEAD_SUFFIX = "AC"
P5_SPACER = "GCCTGTCCGCGG"
S3_RANDOM_TAIL = "NNNGGNNNB"
I7_INDEX_READ = "N" * 8
TSO = rt.SMART_HANDLE + "GAAT" + "GGG"
P5_HYBRID = il.P5 + P5_SPACER + rt.SMART_HANDLE + BEAD_SUFFIX
CUSTOM_R1 = P5_SPACER + rt.SMART_HANDLE + BEAD_SUFFIX


def bead_oligo() -> Construct:
    return Construct([
        seg("bead prefix", BEAD_PREFIX), seg("SMART handle", rt.SMART_HANDLE, "tso"),
        seg("bead constant", BEAD_SUFFIX),
        seg("cell barcode", "B" * 12, "cbc", placeholder=True),
        seg("UMI", "N" * 8, "umi", placeholder=True), seg("poly(T)", "T" * 30),
    ], name="Seq-Well S3 bead oligo")


def first_strand() -> Construct:
    return Construct([
        *bead_oligo(), seg("copied transcript", "X" * 28, placeholder=True),
    ], name="Seq-Well S3 bead-extended first-strand cDNA")


def p5_primer() -> Construct:
    return Construct([
        seg("P5", il.P5, "p5"), seg("spacer", P5_SPACER),
        seg("SMART handle", rt.SMART_HANDLE, "tso"), seg("AC", BEAD_SUFFIX),
    ], name="P5-SMART hybrid; terminal *A*C phosphorothioate bonds")


def n7xx_primer() -> Construct:
    return Construct([
        seg("P7", il.P7, "p7", inferred=True),
        seg("i7 index read", I7_INDEX_READ, "cbc", placeholder=True),
        seg("s7", nx.S7, "s7", inferred=True),
    ], name="N7xx library-PCR primer; unassigned eight-base index")


def tso_oligo() -> list[Segment]:
    return [seg("SMART handle", rt.SMART_HANDLE, "tso"), seg("GAAT", "GAAT"),
            seg("rGrGrG", "rGrGrG", placeholder=True)]


def randomer() -> list[Segment]:
    return [seg("SMART handle", rt.SMART_HANDLE, "tso"), seg("GA", "GA"),
            seg("random priming tail", S3_RANDOM_TAIL, placeholder=True,
                bottom=iupac_complement(S3_RANDOM_TAIL))]


def rt_scene(insert_nt: int = 28) -> Scene:
    mrna = [seg("transcript", "X" * insert_nt, placeholder=True),
            seg("poly(A)", "A" * 30)]
    sc = Scene()
    sc.strand("mRNA", mrna, label="mRNA", mod3="poly(A)")
    sc.anneal("bead", list(bead_oligo()), to="mRNA", pair=("poly(T)", "poly(A)"),
              label="bead primer")
    sc.arrow("bead", "reverse transcription; template switching may occur")
    return sc


def s3_template_parts():
    """A representative unswitched, bead-bound cDNA with an internal landing window."""
    before = [*bead_oligo(), seg("proximal copied transcript", "X" * 19, placeholder=True)]
    landing = seg("compatible randomer window", iupac_complement(S3_RANDOM_TAIL)[::-1],
                  placeholder=True, inferred=True)
    after = seg("distal unpaired transcript copy", "X" * 8, placeholder=True)
    return before, landing, after


def stripped_template_state():
    before, landing, after = s3_template_parts()
    sc = Scene()
    sc.strand("bead cDNA", [*before, landing, after],
              label="representative bead-bound unswitched cDNA after RNA stripping")
    sc.note("bead cDNA", "The landing window shows compatible base classes. Its native "
                        "transcript position and occupancy are unassigned.")
    return sc


def s3_second_strand():
    before, _, _ = s3_template_parts()
    return Construct([*randomer(), *complement_segments(before)],
                     name="randomer/Klenow second strand")


def random_second_strand_scene(*, copied=False):
    sc = stripped_template_state()
    primer = list(s3_second_strand()) if copied else randomer()
    sc.anneal("randomer", primer, to="bead cDNA",
              pair=("random priming tail", "compatible randomer window"),
              unpaired=("SMART handle", "GA"),
              label="randomer and copied bead-proximal strand" if copied else "S3 randomer")
    if copied:
        sc.junction("randomer", "random priming tail", primer[len(randomer())].name,
                    "inferred start of Klenow extension")
    else:
        sc.arrow("randomer", "Klenow exo-minus copies toward the bead")
    return sc


def selected_tagmented_strand(insert_nt: int = 28) -> Construct:
    return Construct([
        seg("SMART handle",rt.SMART_HANDLE,"tso"),seg("bead constant",BEAD_SUFFIX),
        seg("cell barcode","B"*12,"cbc",placeholder=True),
        seg("UMI","N"*8,"umi",placeholder=True),seg("poly(T)","T"*30),
        seg("cDNA","X"*insert_nt,placeholder=True),
        seg("mosaic end reverse complement",nx.ME_RC,"me",inferred=True),
        seg("s7 reverse complement",nx.S7_RC,"s7",inferred=True)],
        name="Seq-Well S3 selected bead-end fragment")


SEQ_PRIMERS = (
    sp.custom("Read 1", "Seq-Well S3 custom Read 1", CUSTOM_R1,
              "Hughes et al. 2020 Key Resources Table"),
    sp.NEXTERA["I1"], sp.NEXTERA["R2"],
)
RUN_ROLES = ("Read 1", "Index 1 (i7)", "Read 2")
RECOMMENDED_NEXTSEQ_CYCLES = {"Read 1": 20, "Index 1 (i7)": 8, "Read 2": 50}
UNASSIGNED_INDEX_ROLES = ("Index 2 (i5)",)


def final_library(insert_nt: int = 28) -> Construct:
    lib = Construct([
        seg("P5", il.P5, "p5"), seg("custom spacer", P5_SPACER),
        seg("SMART handle", rt.SMART_HANDLE, "tso"), seg("bead constant", BEAD_SUFFIX),
        seg("cell barcode", "B" * 12, "cbc", placeholder=True),
        seg("UMI", "N" * 8, "umi", placeholder=True), seg("poly(T)", "T" * 30),
        seg("cDNA", "X" * insert_nt, placeholder=True),
        seg("mosaic end reverse complement", nx.ME_RC, "me", inferred=True),
        seg("s7 reverse complement", nx.S7_RC, "s7", inferred=True),
        seg("i7 index read", I7_INDEX_READ, "cbc", placeholder=True),
        seg("P7 reverse complement", il.P7_RC, "p7", inferred=True),
    ], name="Seq-Well S3 sequencing library")
    problems = sp.verify(lib, SEQ_PRIMERS, required_roles=RUN_ROLES)
    if problems:
        raise ValueError("invalid final Seq-Well S3 construct: " + "; ".join(problems))
    return lib


def final_scene() -> Scene:
    return Scene.duplex(list(final_library()), label="library")


def protocol_graph() -> ProtocolGraph:
    source="Defining source: https://doi.org/10.1016/j.immuni.2020.09.015"
    author_protocol="Hughes et al. Seq-Well S3 Master Protocol (June 2019), pp. 18–24, 39: https://shaleklab.com/wp-content/uploads/2024/02/Hughes.et_.al_.Master.Protocol.pdf"
    graph=ProtocolGraph("Seq-Well S3",authority=source)
    cells=graph.input("cells","single-cell suspension",MaterialKind.BIOLOGICAL,primary=True)
    beads=graph.input("barcoded_beads","barcoded capture beads",MaterialKind.ADAPTER,
                      state=bead_oligo(),source=author_protocol)
    membrane=graph.input("membrane","semipermeable nanowell membrane",MaterialKind.CONDITION)
    captured=graph.product("captured_rna","nanowell-confined bead-captured poly(A) RNA",
                           MaterialKind.MOLECULAR,state=rt_scene())
    empty=graph.product("empty_wells","unproductive cell/bead loading outcomes",
                        MaterialKind.WASTE)
    graph.react("partition_capture","Load cells and beads into membrane-sealed nanowells",
                StepKind.PARTITION,
                ((cells,InputRole.TEMPLATE),(beads,InputRole.STRUCTURAL),
                 (membrane,InputRole.CONDITION)),(captured,empty))
    graph.discard(empty,"wells without a productive cell-bead pairing do not yield library")
    rt_enzyme=graph.input("reverse_transcriptase","reverse transcriptase",MaterialKind.CATALYST)
    first=graph.product("first_strand","bead-barcoded first-strand cDNA",
                        MaterialKind.MOLECULAR,state=first_strand())
    graph.react("reverse_transcribe","Synthesize bead-barcoded first-strand cDNA",
                StepKind.REVERSE_TRANSCRIPTION,
                ((captured,InputRole.TEMPLATE),(beads,InputRole.STRUCTURAL),
                 (rt_enzyme,InputRole.CATALYST)),(first,))
    tso=graph.input("tso","template-switching oligo",MaterialKind.OLIGO,
                    state=tuple(tso_oligo()))
    switched=graph.product("switched_cdna","template-switched cDNA molecules",
                           MaterialKind.MOLECULAR)
    unswitched=graph.product("unswitched_cdna","cDNA molecules without a template switch",
                             MaterialKind.MOLECULAR)
    graph.react("template_switch","Resolve template-switched and unswitched cDNA fractions",
                StepKind.TEMPLATE_SWITCHING,
                ((first,InputRole.TEMPLATE),(tso,InputRole.STRUCTURAL),
                 (rt_enzyme,InputRole.CATALYST)),(switched,unswitched))
    exonuclease=graph.input("exonuclease_i","Exonuclease I",MaterialKind.CATALYST)
    cleaned=graph.product("exo_cleaned_cdna","bead-bound first strands after Exonuclease I",
                          MaterialKind.MOLECULAR)
    unused_primers=graph.product("unused_capture_primers","digested unextended capture primers",
                                 MaterialKind.MOLECULAR)
    graph.react("exonuclease_cleanup","Digest unextended oligos with Exonuclease I",
                StepKind.DIGESTION,
                ((switched,InputRole.TEMPLATE),(unswitched,InputRole.TEMPLATE),
                 (exonuclease,InputRole.CATALYST)),(cleaned,unused_primers),
                source=author_protocol)
    graph.mark_terminal(Terminal(unused_primers.id,Disposition.UNRESOLVED,"Digestion products pass through subsequent TE-SDS/TE-Tween washes; exact recovery is not represented as a separate graph step."))
    alkali=graph.input("alkali","RNA-stripping alkali",MaterialKind.CONDITION)
    te_wash=graph.input("te_wash","1xTE wash after NaOH",MaterialKind.CONDITION,
                        source=author_protocol)
    stripped=graph.product("stripped_first_strand","RNA-stripped bead-bound first strands",
                           MaterialKind.MOLECULAR,state=stripped_template_state(),inferred=True)
    removed_rna=graph.product("removed_rna","hydrolysed RNA template",MaterialKind.WASTE)
    graph.react("strip_rna","Strip RNA with NaOH; wash bead cDNA with 1xTE",
                StepKind.STRAND_SEPARATION,
                ((cleaned,InputRole.TEMPLATE),(alkali,InputRole.CONDITION),
                 (te_wash,InputRole.CONDITION)),
                (stripped,removed_rna),source=author_protocol)
    graph.discard(removed_rna,"the RNA template is removed before random second-strand synthesis")
    randomer_input=graph.input("s3_randomer","S3 random second-strand primer",
                               MaterialKind.OLIGO,state=tuple(randomer()))
    klenow=graph.input("klenow","Klenow exo-minus polymerase",MaterialKind.CATALYST)
    rescued=graph.product("random_primed_cdna","random-primed second-strand cDNA molecules",
                          MaterialKind.MOLECULAR, state=tuple(random_second_strand_scene(copied=True).rows()),
                          chemical_state=s3_second_strand(), inferred=True)
    graph.react("random_second_strand","INFERRED register — make a handle-tagged second strand on bead-bound cDNA",
                StepKind.EXTENSION,
                ((stripped,InputRole.TEMPLATE),(randomer_input,InputRole.STRUCTURAL),
                 (klenow,InputRole.CATALYST)),(rescued,),source=author_protocol)
    graph.annotate(DetailView("random_second_strand", "INFERRED — randomer docking on bead cDNA",
                              "An internal site shows the complementary IUPAC classes. "
                              "The exact occupied register varies with the transcript.",
                              state=random_second_strand_scene()))
    wash = graph.input("post_s3_wash", "TE-Tween, TE and water washes before WTA",
                       MaterialKind.SELECTION)
    recovered = graph.product("washed_s3_duplex", "bead-retained second-strand reaction products",
                              MaterialKind.MOLECULAR, state=rescued.state,
                              chemical_state=rescued.chemical_state, inferred=True)
    wash_waste = graph.product("post_s3_waste", "separated wash fractions", MaterialKind.WASTE)
    graph.react("post_s3_cleanup", "Wash the S3 products before cDNA amplification",
                StepKind.CLEANUP, ((rescued,InputRole.TEMPLATE),(wash,InputRole.SELECTION)),
                (recovered,wash_waste), source=author_protocol)
    graph.discard(wash_waste, "wash fractions physically removed before WTA")
    smart=graph.input("smart_primer","SMART PCR primer",MaterialKind.OLIGO,
                      state=Construct([seg("SMART handle",rt.SMART_HANDLE,"tso")]),
                      source="Hughes et al. 2020 Key Resources, SMART PCR Primer")
    preamp_pol=graph.input("preamp_polymerase","WTA PCR polymerase",MaterialKind.CATALYST)
    smart_copy = PrimerExtension(
        recovered.chemical_state, smart.state, len(rt.SMART_HANDLE),
        statement="The SMART primer pairs to the copied bead handle on the Klenow strand. "
                  "Its extension copies the randomer's 5′ SMART handle to complete the opposite end.")
    first_wta_strand = smart_copy.product("SMART-primed strand with both WTA sites")
    first_duplex = Scene()
    first_duplex.strand("SMART copy", list(first_wta_strand), label="new WTA strand")
    first_duplex.anneal("Klenow template", list(recovered.chemical_state), to="SMART copy",
                        pair=("SMART handle'", first_wta_strand.segments[0].name),
                        label="original Klenow strand with upstream copied spacer")
    first_wta = graph.product("wta_first_copy", first_wta_strand.name, MaterialKind.MOLECULAR,
                              state=first_duplex,
                              chemical_state=first_wta_strand, inferred=True)
    # The retained pool contains both strands and possibly other classes. PrimerExtension
    # tracks just the selected strand, while the full native duplex remains visible.
    wta_source = "Hughes et al. 2020, STAR Methods PCR Amplification"
    carried_smart = graph.product("wta_carried_smart", "SMART primer in the same WTA reaction",
                                  MaterialKind.OLIGO, state=smart.state, source=wta_source)
    carried_polymerase = graph.product("wta_carried_polymerase", "KAPA mix in the same WTA reaction",
                                        MaterialKind.CATALYST, source=wta_source)
    graph.react("wta_founder", "INFERRED within WTA — SMART primer copies the Klenow strand",
                StepKind.EXTENSION, ((recovered,InputRole.TEMPLATE),(smart,InputRole.STRUCTURAL),
                                     (preamp_pol,InputRole.CATALYST)),
                (first_wta, carried_smart, carried_polymerase),geometry=smart_copy)
    amplified=graph.product("amplified_cdna","amplified S3 WTA cDNA",
                            MaterialKind.MOLECULAR,state=Scene.duplex(list(first_wta_strand)),
                            chemical_state=first_wta_strand)
    graph.react("preamp","Amplify the completed cDNA duplex (4 cycles plus 9–12 additional cycles total)",
                StepKind.PCR,
                ((first_wta,InputRole.TEMPLATE),(carried_smart,InputRole.STRUCTURAL),
                 (carried_polymerase,InputRole.CATALYST)),(amplified,),
                geometry=PCRGeometry.symmetric(
                    first_wta_strand,PCRPrimer("SMART PCR primer",rt.SMART_HANDLE),
                    statement="The Key Resources Table prints the SMART primer. The "
                              "representative WTA copy supplies both opposing sites."))
    wta_pool_source = author_protocol + " (p. 21, Purification of PCR products)"
    peers = graph.input("parallel_wta_products", "WTA products from the other bead-PCR tubes",
                        MaterialKind.MOLECULAR, source=wta_pool_source)
    pooled_wta = graph.product("pooled_wta_cdna", "Pooled products from separate bead-WTA reactions",
                               MaterialKind.MOLECULAR, state=amplified.state,
                               chemical_state=amplified.chemical_state)
    graph.react("pool_wta_products", "Pool independent bead-WTA products before SPRI",
                StepKind.POOL, ((amplified, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)),
                (pooled_wta,), changes_molecule=False, source=wta_pool_source)
    graph.declare_reviewed_scope((peers.id, "pool_wta_products", pooled_wta.id), wta_pool_source)
    wta_input = pooled_wta
    for round_number, ratio in ((1, "0.6×"), (2, "0.8×")):
        key = f"wta_spri_{round_number}"
        beads = graph.input(key + "_beads", f"AMPure beads at {ratio}", MaterialKind.SELECTION)
        recovered_wta = graph.product(key + "_kept", f"WTA products after {ratio} SPRI",
                                      MaterialKind.MOLECULAR, state=wta_input.state,
                                      chemical_state=wta_input.chemical_state)
        removed_wta = graph.product(key + "_excluded", "Excluded SPRI fractions", MaterialKind.WASTE)
        graph.react(key, f"Recover WTA cDNA by {ratio} SPRI", StepKind.CLEANUP,
                    ((wta_input, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                    (recovered_wta, removed_wta), changes_molecule=False, source=wta_source)
        graph.discard(removed_wta, "Outside the retained WTA cDNA fraction.")
        graph.declare_reviewed_scope((key, beads.id), wta_source)
        wta_input = recovered_wta
    wta_qc = graph.product("wta_qubit_sample", "WTA concentration sample", MaterialKind.QC)
    retained_wta = graph.product("wta_after_qc", "WTA retained after concentration sampling",
                                 MaterialKind.MOLECULAR, state=wta_input.state,
                                 chemical_state=wta_input.chemical_state)
    graph.react("allocate_wta_qc", "Withdraw a concentration sample from purified WTA",
                StepKind.SPLIT, ((wta_input, InputRole.TEMPLATE),), (wta_qc, retained_wta),
                changes_molecule=False, source=wta_source)
    qubit_wta = graph.input("wta_qubit_assay", "Qubit fluorometer", MaterialKind.CONDITION)
    concentration = graph.product("wta_qubit_result", "WTA cDNA concentration", MaterialKind.QC)
    graph.react("measure_wta_concentration", "Measure WTA concentration with Qubit",
                StepKind.GENERIC, ((wta_qc, InputRole.TEMPLATE),
                                   (qubit_wta, InputRole.CONDITION)),
                (concentration,), changes_molecule=False, source=wta_source)
    graph.mark_terminal(Terminal(concentration.id, Disposition.QC, "Independent analytical material."))
    library_source = "Hughes et al. 2020, STAR Methods Sequencing Library Preparation"
    wta_draw = graph.product("wta_for_tagmentation", "1 ng WTA at 0.2 ng/µL",
                             MaterialKind.MOLECULAR, state=retained_wta.state,
                             chemical_state=retained_wta.chemical_state)
    wta_remainder = graph.product("wta_remainder", "Remaining retained WTA, if any",
                                  MaterialKind.MOLECULAR, state=retained_wta.state)
    graph.react("allocate_tagmentation", "Draw the 1 ng WTA input for tagmentation",
                StepKind.SPLIT, ((retained_wta, InputRole.TEMPLATE),), (wta_draw, wta_remainder),
                changes_molecule=False, source=library_source)
    graph.mark_terminal(Terminal(wta_remainder.id, Disposition.UNRESOLVED,
                                 "Residual quantity and fate are unassigned."))
    graph.declare_reviewed_scope(("allocate_wta_qc", "wta_qubit_assay",
                                  "measure_wta_concentration"), wta_source)
    graph.declare_reviewed_scope(("allocate_tagmentation",), library_source)
    transposome=graph.input("transposome","Nextera transposome",MaterialKind.ADAPTER)
    tn5=graph.input("tn5","Tn5 transposase",MaterialKind.CATALYST)
    selected=selected_tagmented_strand()
    tagged=graph.product("selected_tagmented",selected.name,MaterialKind.MOLECULAR,state=selected)
    waste=graph.product("tagment_waste","tagmentation products without the bead end",
                        MaterialKind.MOLECULAR)
    graph.react("tagment","INFERRED — standard Nextera arms on tagmented cDNA",StepKind.TAGMENTATION,
                ((wta_draw,InputRole.TEMPLATE),(transposome,InputRole.STRUCTURAL),
                 (tn5,InputRole.CATALYST)),(tagged,waste))
    nt = graph.input("neutralization_buffer", "Nextera XT Buffer NT", MaterialKind.CONDITION)
    neutralized = graph.product("neutralized_tagmented", "Neutralized tagmentation mixture",
                                MaterialKind.MOLECULAR, state=tagged.state,
                                chemical_state=selected)
    graph.react("neutralize_tagmentation", "Neutralize the whole tagmentation mixture with Buffer NT",
                StepKind.QUENCHING, ((tagged, InputRole.TEMPLATE), (waste, InputRole.TEMPLATE),
                                     (nt, InputRole.CONDITION)), (neutralized,),
                source="Hughes et al. 2020, STAR Methods Sequencing Library Preparation")
    p5=graph.input("p5_primer","P5-SMART selective primer",MaterialKind.OLIGO,
                   state=p5_primer(),source="Hughes et al. 2020 Key Resources, P5-SMART Hybrid Oligo (*A*C)")
    p7=graph.input("p7_primer","N7xx indexed primer",MaterialKind.OLIGO,
                   state=n7xx_primer(),source="Hughes et al. 2020 Sequencing Library Preparation: N700 family; official Illumina Nextera PCR arms")
    library_pol=graph.input("library_polymerase","library PCR polymerase",MaterialKind.CATALYST)
    final=final_library()
    geometry = PCRGeometry.exact(
        neutralized.chemical_state,
        PCRPrimer("P5-SMART", p5.state.top(),
                  anneal_nt=len(rt.SMART_HANDLE) + len(BEAD_SUFFIX)),
        PCRPrimer("N7xx", p7.state.top(), anneal_nt=len(nx.S7)),
        statement="Hughes Key Resources prints P5-SMART. The N7xx boundary uses the "
                  "Illumina Nextera PCR arm and leaves the eight-base member unassigned.")
    indexed = pcr_product(geometry, p5.state, p7.state, name=final.name, whole_placeholders=True)
    if not PrimerExtension.matches_reference(indexed, final):
        raise ValueError("The derived S3 product must retain the barcode, UMI and sample index")
    library=graph.product("library", final.name + " with co-carried material", MaterialKind.LIBRARY,
                          state=final, chemical_state=indexed)
    graph.react("library_pcr","INFERRED — 12-cycle library PCR selects bead-end/Nextera fragments",
                StepKind.PCR,
                ((neutralized,InputRole.TEMPLATE),(p5,InputRole.STRUCTURAL),
                 (p7,InputRole.STRUCTURAL),(library_pol,InputRole.CATALYST)),(library,), geometry=geometry)
    cleanup_targets = []
    for round_number, ratio in ((1, "0.6×"), (2, "0.8×")):
        key = f"library_spri_{round_number}"
        beads = graph.input(key + "_beads", f"SPRI beads at {ratio} volume ratio",
                            MaterialKind.SELECTION)
        recovered = graph.product(key + "_retained", f"Library retained after SPRI round {round_number}",
                                  MaterialKind.LIBRARY, state=library.state)
        supernatant = graph.product(key + "_waste", "Material outside the retained fraction",
                                    MaterialKind.WASTE)
        graph.react(key, f"Purify the library with {ratio} SPRI", StepKind.CLEANUP,
                    ((library, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                    (recovered, supernatant))
        graph.discard(supernatant, "Removed during this physical SPRI workup.")
        cleanup_targets.extend((beads.id, key, recovered.id))
        library = recovered
    qc_source = "Hughes et al. 2020, STAR Methods, sequencing library construction"
    qubit = graph.product("library_qubit", "Qubit concentration aliquot", MaterialKind.QC)
    sizing = graph.product("library_size_qc", "D1000 High Sensitivity size-profile aliquot",
                           MaterialKind.QC)
    retained = graph.product("library_after_qc", "Purified library retained for sequencing",
                             MaterialKind.LIBRARY, state=library.state)
    graph.react("allocate_final_qc", "Withdraw separate aliquots for library concentration and size QC",
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (qubit, sizing, retained),
                changes_molecule=False, source=qc_source)
    for key, aliquot, label, result_label in (
        ("qubit", qubit, "Qubit fluorometer", "Library concentration"),
        ("sizing", sizing, "Agilent High Sensitivity D1000 ScreenTape", "Fragment-size distribution"),
    ):
        assay = graph.input(key + "_assay", label, MaterialKind.CONDITION, source=qc_source)
        result = graph.product(key + "_result", result_label, MaterialKind.QC)
        graph.react("measure_" + key, "Measure " + result_label.lower(), StepKind.GENERIC,
                    ((aliquot, InputRole.TEMPLATE), (assay, InputRole.CONDITION)),
                    (result,), changes_molecule=False, source=qc_source)
        graph.mark_terminal(Terminal(result.id, Disposition.QC, "Independent analytical material."))
        graph.declare_reviewed_scope((assay.id, "measure_" + key), qc_source)
    graph.declare_reviewed_scope(("allocate_final_qc", retained.id), qc_source)
    load_source = "Hughes et al. 2020, STAR Methods, DNA Sequencing and Alignment of PBMC Optimization samples."
    target = graph.input("loading_reference", "Published PBMC NextSeq loading concentration: 2.2 pM",
                         MaterialKind.CONDITION, source=load_source)
    loaded = graph.product("sequencing_contribution", "Selected library contribution for acquisition",
                           MaterialKind.LIBRARY, state=retained.state)
    rest = graph.product("unloaded_library", "Library stock outside the loading contribution",
                         MaterialKind.LIBRARY, state=retained.state)
    graph.react("allocate_loading", "Allocate retained library for sequencing", StepKind.SPLIT,
                ((retained, InputRole.TEMPLATE), (target, InputRole.CONDITION)), (loaded, rest),
                changes_molecule=False, source=load_source)
    graph.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED, "Untransferred amount and fate are unspecified."))
    graph.declare_reviewed_scope((target.id, "allocate_loading", loaded.id), load_source)
    custom_read1 = graph.input("custom_read1_stock", "Separately supplied Seq-Well S3 Read 1 primer",
                               MaterialKind.OLIGO, state=Construct([seg("Custom Read 1", CUSTOM_R1)]),
                               source=load_source)
    configured = graph.product("configured_nextseq_library", "Loaded PBMC library with instrument priming configured",
                               MaterialKind.LIBRARY, state=loaded.state)
    graph.react("configure_custom_read1", "Supply the custom Read 1 primer for the NextSeq run",
                StepKind.GENERIC, ((loaded, InputRole.TEMPLATE), (custom_read1, InputRole.STRUCTURAL)),
                (configured,), changes_molecule=False, source=load_source)
    graph.declare_reviewed_scope(("custom_read1_stock", "configure_custom_read1", "configured_nextseq_library"),
                                  load_source)
    graph.sequence(configured,SequencingPlan(
        library=final,primers=SEQ_PRIMERS,acquired_roles=RUN_ROLES,
        unassigned_roles=UNASSIGNED_INDEX_ROLES,
        read_lengths=RECOMMENDED_NEXTSEQ_CYCLES, read_length_basis="recommended",
        read_uses={"Read 1":"extract","Index 1 (i7)":"demultiplex","Read 2":"include"},
        limitation="The PBMC optimization Methods report a NextSeq 500 instrument and separately "
                   "name NextSeq 550 v2 sequencing kits. The method specifies the custom Read 1 "
                   "primer and Nextera N700 sample indices. The 75-cycle rating describes the "
                   "kit. Read 1’s 12-base barcode and 8-base UMI are feature spans, and the "
                   "lengths displayed from the reference protocol are recommendations. The "
                   "executed per-read cycles and index member remain unassigned."))
    graph.declare_reviewed_scope((
        "cells","barcoded_beads","membrane","partition_capture","reverse_transcriptase",
        "reverse_transcribe","tso","template_switch","exonuclease_i","exonuclease_cleanup",
        "alkali","te_wash","strip_rna","s3_randomer","klenow","random_second_strand","post_s3_wash",
        "post_s3_cleanup","washed_s3_duplex","post_s3_waste",
        "smart_primer","preamp_polymerase","wta_founder","wta_first_copy",
        "preamp","transposome","tn5","tagment","neutralization_buffer","neutralize_tagmentation","p5_primer","p7_primer",
        "library_polymerase","library_pcr","library", *cleanup_targets),source)
    graph.annotate(SourceDiscrepancy(
        target="s3_randomer", title="Randomer length in the supplement",
        claims=(
            SourceClaim("Hughes et al. Supplementary oligo table, S3 Randomer",
                        "The tail is NNNGGNNNB: nine positions, seven degenerate and two fixed G."),
            SourceClaim("Supplementary Figure S1A legend", "Calls this a random octamer.")),
        model_choice="The molecular model uses the printed nine-position NNNGGNNNB tail.",
        evidence="The oligo table gives the actual synthesis sequence; the pairing scene uses that tail.",
        uncertainty="The legend's intended meaning of octamer is not explained.",
        slot=AnnotationSlot.INTRO))
    graph.annotate(SourceDiscrepancy(
        target="strip_rna", title="Ambiguous TE wash concentration",
        claims=(
            SourceClaim("Hughes et al. 2020 STAR Methods, second-strand synthesis; PMC JATS line 491",
                        "The text says 1 M TE."),
            SourceClaim("Hughes et al. 2020 Document S1, S3 Master Protocol p. 19; mmc1 extracted line 3644",
                        "The detailed wash instruction says 1xTE."),
            SourceClaim("Hughes et al. 2019 author S3 Master Protocol p. 19, step 4",
                        "The earlier author protocol also says 1xTE.")),
        model_choice="The graph follows the detailed 1xTE wash after 0.1 M NaOH stripping.",
        evidence="Both stepwise author protocols state 1xTE; the 2020 prose's 1 M TE is inconsistent with them.",
        uncertainty="The published prose has not been formally corrected; the reason for its 1 M wording is unknown.",
        slot=AnnotationSlot.INTRO))
    graph.annotate(Highlight(
        target="exonuclease_cleanup",title="Exonuclease I precedes S3 second-strand synthesis",
        explanation="The author S3 Master Protocol pp. 18–19 treats the beads with Exonuclease I, then NaOH strips RNA before dN-SMRT/Klenow second-strand synthesis.",
        slot=AnnotationSlot.AFTER_WORKFLOW))
    graph.annotate(SourceDiscrepancy(
        target="preamp",title="KAPA master-mix strength",
        claims=(
            SourceClaim("Hughes et al. 2020 STAR Methods; PMC JATS line 495",
                        "The WTA recipe says 25 µL of KAPA 5X Mastermix in a 40 µL mix."),
            SourceClaim("Hughes et al. 2020 Key Resources; PMC JATS lines 393 and 409",
                        "The named KK2602 reagent is KAPA 2x HiFi HotStart PCR mix."),
            SourceClaim("Hughes et al. 2020 Document S1, S3 Master Protocol p. 19; mmc1 line 3663",
                        "The stepwise recipe says 25 µL of 2X KAPA HiFi Hotstart Readymix.")),
        model_choice="The graph names KAPA HiFi PCR without assigning a stock concentration; the detailed 2X recipe is used in the note.",
        evidence="The named catalogue reagent and both stepwise author protocols agree on 2X.",
        uncertainty="The published STAR Methods 5X wording has not been formally corrected.",
        slot=AnnotationSlot.INTRO))
    graph.annotate(SourceDiscrepancy(
        target="tagment",title="Nextera TD/ATM volume split",
        claims=(
            SourceClaim("Hughes et al. 2020 STAR Methods; PMC JATS line 509",
                        "One ng WTA is combined with 10 µL Buffer TD and 5 µL Buffer ATM."),
            SourceClaim("Hughes et al. 2020 Document S1, S3 Master Protocol p. 22; mmc1 line 3810",
                        "The detailed recipe uses 11 µL Nextera TD and 4 µL ATM."),
            SourceClaim("Hughes et al. 2019 author S3 Master Protocol p. 22, step 3",
                        "The earlier author protocol also uses 11 µL TD and 4 µL ATM.")),
        model_choice="The graph records Nextera XT tagmentation without a numeric buffer/transposase split.",
        evidence="Both source recipes total 20 µL with 5 µL cDNA, but assign different TD and ATM volumes.",
        uncertainty="The authors do not explain whether the split changed between runs or is a transcription error.",
        slot=AnnotationSlot.INTRO))
    graph.annotate(Highlight(
        target="library", title="Displayed read configuration and Nextera context",
        explanation="The displayed reference 20/8/50 Read 1/Index 1/Read 2 configuration is recommended in the published Document S1, the June 2019 author guide p. 24 and the 2023 chapter section 3.14. The PBMC Methods name a 75-cycle kit without stating the exact allocation to the three reads. The 2019 guide separately lists NovaSeq Read 2 50–80 cycles, optional Index 2, and bead-lot-dependent 21-cycle Read 1. Those variants are not assigned to this single-index construct. The inferred Nextera right arm uses the official vendor family context; the historical kit revision and N700 member remain unassigned.",
        slot=AnnotationSlot.AFTER_WORKFLOW))
    return graph.require_publishable()
