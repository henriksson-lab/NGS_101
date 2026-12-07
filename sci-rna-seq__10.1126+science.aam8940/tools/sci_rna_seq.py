"""Molecular construct model for sci-RNA-seq (Cao et al., 2017)."""
from __future__ import annotations

import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (DetailView, Highlight, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind, Terminal, Disposition)

UMI_FEATURE = feature("umi", "umi", "random")
RT_BARCODE = feature("cell_barcode_rt", "cell_barcode", "combinatorial",
                     group="cell_barcode", part="RT round")
I5_FEATURE = feature("cell_barcode_i5", "cell_barcode", "combinatorial",
                     group="cell_barcode", part="PCR well i5")
I7_FEATURE = feature("cell_barcode_i7", "cell_barcode", "combinatorial",
                     group="cell_barcode", part="PCR well i7")
FEATURES = {"UMI": UMI_FEATURE, "RT barcode": RT_BARCODE, "i5": I5_FEATURE,
            "i7": I7_FEATURE, "i7 reverse complement": I7_FEATURE}


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    kw.setdefault("feature", FEATURES.get(name))
    return Segment(name=name, top=top, tag=tag, **kw)


HANDLE = il.TRUSEQ_READ1[-18:]
RT_TEMPLATE = HANDLE + "N" * 8 + "N" * 10 + "T" * 30 + "VN"
P5_TEMPLATE = il.P5 + "N" * 10 + il.TRUSEQ_READ1
P7_TEMPLATE = il.P7 + "N" * 10 + nx.S7


def rt_primer() -> list[Segment]:
    return [seg("Read 1 handle", HANDLE, "r1"),
            seg("UMI", "U" * 8, "umi", placeholder=True),
            seg("RT barcode", "B" * 10, "cbc", placeholder=True),
            seg("dT30", "T" * 30), seg("V", "V", placeholder=True),
            seg("N", "N", placeholder=True)]


def p5_primer() -> list[Segment]:
    return [seg("P5", il.P5, "p5"), seg("i5", "I" * 10, "cbc", placeholder=True),
            seg("TruSeq Read 1", il.TRUSEQ_READ1, "r1")]


def p7_primer() -> list[Segment]:
    return [seg("P7", il.P7, "p7"), seg("i7", "J" * 10, "cbc", placeholder=True),
            seg("s7", nx.S7, "s7")]


def rt_scene() -> Scene:
    mrna = [seg("RNA body", "X" * 28, placeholder=True), seg("poly(A)", "A" * 30)]
    sc = Scene()
    sc.strand("mRNA", mrna, label="mRNA")
    sc.anneal("RT primer", rt_primer(), to="mRNA", pair=("dT30", "poly(A)"),
              label="barcoded RT primer", unpaired=("V", "N"))
    sc.arrow("RT primer", "reverse transcriptase")
    return sc


def first_strand() -> Construct:
    return Construct([*rt_primer(), seg("antisense cDNA", "X" * 34, placeholder=True)],
                     name="sci-RNA-seq first strand")


def second_strand_scene() -> Scene:
    first = first_strand()
    sc = Scene.duplex(list(first), label="cDNA")
    sc.labels("top")
    return sc


def selected_tagmented_strand(insert_nt: int = 34) -> Construct:
    """RT-primer end through the nearest s7 insertion after gap fill."""
    return Construct([
        seg("Read 1 handle", HANDLE, "r1"),
        seg("UMI", "U" * 8, "umi", placeholder=True),
        seg("RT barcode", "B" * 10, "cbc", placeholder=True),
        seg("poly(T)", "T" * 30), seg("V", "V", placeholder=True),
        seg("N", "N", placeholder=True),
        seg("antisense cDNA", "X" * insert_nt, placeholder=True),
        seg("mosaic end reverse complement", nx.ME_RC, "me", inferred=True),
        seg("s7 reverse complement", nx.S7_RC, "s7"),
    ], name="selected sci-RNA-seq tagmented strand")


def selected_transferred_end(filled: Construct) -> Scene:
    """Show the selected RT/s7 end after transfer and before polymerase extension."""
    *rt_end, insert, mosaic, s7 = filled
    shared = seg("paired transcript cDNA", insert.top[:-nx.TAGMENTATION_GAP], placeholder=True)
    gap = seg("target segment across the stagger", insert.top[-nx.TAGMENTATION_GAP:],
              placeholder=True, inferred=True)
    short = [*rt_end, shared]
    transferred = complement_segments([*short, gap, mosaic, s7])
    scene = Scene()
    scene.strand("RT side", short, label="RT-primed strand before gap fill", mod3="OH")
    scene.anneal("s7 side", transferred, to="RT side", pair=(shared.name + "'", shared.name),
                 label="INFERRED — strand bearing the transferred s7 adapter")
    scene.mark("s7 side", gap.name + "'", f"{nx.TAGMENTATION_GAP}-nt stagger")
    scene.arrow("RT side", "Extend across the stagger and copy the transferred adapter")
    return scene


SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.NEXTERA["I1"],
               sp.TRUSEQ["I2"], sp.NEXTERA["R2"])


def final_library(insert_nt: int = 34) -> Construct:
    selected = selected_tagmented_strand(insert_nt)
    lib = Construct([
        seg("P5", il.P5, "p5"),
        seg("i5", "I" * 10, "cbc", placeholder=True),
        seg("TruSeq Read 1", il.TRUSEQ_READ1, "r1"),
        *list(selected)[1:],
        seg("i7 reverse complement", "J" * 10, "cbc", placeholder=True),
        seg("P7 reverse complement", il.P7_RC, "p7"),
    ], name="sci-RNA-seq sequencing library")
    problems = sp.verify(lib, SEQ_PRIMERS)
    if problems:
        raise ValueError("invalid final sci-RNA-seq construct: " + "; ".join(problems))
    return lib


def primer_landings(lib: Construct | None = None):
    lib = lib or final_library()
    out = []
    for primer in SEQ_PRIMERS:
        hit = sp.locate(lib, primer)
        if hit is None:
            raise ValueError(f"{primer.name} does not land on {lib.name}")
        out.append((primer, hit))
    return out


def read1_layout() -> list[tuple[str, str]]:
    return [(x.cycles, x.feature.label) for x in
            sp.feature_spans(final_library(), SEQ_PRIMERS, {"Read 1": 18})]


def protocol_graph() -> ProtocolGraph:
    source="Cao2017 final main: https://doi.org/10.1126/science.aam8940; selected implementation: original preprint Methods https://doi.org/10.1101/104844"
    graph=ProtocolGraph("sci-RNA-seq",authority=source)
    cells=graph.input("fixed_cells","fixed permeabilized cells",MaterialKind.BIOLOGICAL,
                      primary=True)
    primer=graph.input("rt_primer","barcoded anchored oligo-dT RT primer",
                       MaterialKind.OLIGO,state=tuple(rt_primer()))
    rt=graph.input("reverse_transcriptase","SuperScript IV reverse transcriptase",MaterialKind.CATALYST)
    rt_stop=graph.input("rt_stop_solution","2X stop solution (40 mM EDTA, 1 mM spermidine)",
                        MaterialKind.CONDITION)
    first=graph.product("first_strand",first_strand().name,MaterialKind.MOLECULAR,
                        state=first_strand())
    graph.react("reverse_transcribe","Install the RT-well barcode and UMI in fixed cells",
                StepKind.REVERSE_TRANSCRIPTION,
                ((cells,InputRole.TEMPLATE),(primer,InputRole.STRUCTURAL),
                 (rt,InputRole.CATALYST)),(first,))
    stopped_rt = graph.product("stopped_rt_well", "RT-indexed well after EDTA/spermidine addition",
                                MaterialKind.MOLECULAR, state=first.state)
    graph.react("stop_reverse_transcription", "Stop reverse transcription in the well before pooling",
                StepKind.QUENCHING, ((first, InputRole.TEMPLATE), (rt_stop, InputRole.CONDITION)),
                (stopped_rt,), changes_molecule=False)
    other_rt_wells = graph.input("other_rt_wells", "Indexed cells from the other RT wells",
                                  MaterialKind.MOLECULAR)
    pooled_cells = graph.product("pooled_rt_cells", "Pool of RT-indexed cells",
                                 MaterialKind.MOLECULAR, state=first.state)
    graph.react("pool_rt_wells", "Pool the cells from the RT wells", StepKind.POOL,
                ((stopped_rt, InputRole.TEMPLATE), (other_rt_wells, InputRole.TEMPLATE)),
                (pooled_cells,), changes_molecule=False)
    dapi = graph.input("dapi", "DAPI stain (3 µM) for singlet gating", MaterialKind.CONDITION)
    stained = graph.product("stained_cells", "DAPI-stained RT-indexed cells",
                            MaterialKind.MOLECULAR, state=first.state)
    graph.react("stain_cells", "Stain the pooled cells with DAPI", StepKind.GENERIC,
                ((pooled_cells, InputRole.TEMPLATE), (dapi, InputRole.CONDITION)),
                (stained,), changes_molecule=False)
    sorter = graph.input("facs", "FACS well assignment", MaterialKind.SELECTION)
    sorted_cdna = graph.product("sorted_cdna", "First-strand cDNA retained in sorted cells",
                                MaterialKind.MOLECULAR, state=first.state)
    outside_wells = graph.product("outside_sorted_wells", "Cells outside the collected wells",
                                  MaterialKind.MOLECULAR)
    graph.react("sort", "Sort the stained cells into PCR wells", StepKind.SAMPLING,
                ((stained, InputRole.TEMPLATE), (sorter, InputRole.SELECTION)),
                (sorted_cdna, outside_wells), changes_molecule=False)
    graph.mark_terminal(Terminal(outside_wells.id, Disposition.UNRESOLVED,
                                 "Only the collected wells feed second-strand synthesis."))
    second_pol=graph.input("second_strand_polymerase","NEB mRNA Second Strand Synthesis enzyme mix",
                           MaterialKind.CATALYST)
    duplex=graph.product("double_stranded_cdna","double-stranded barcoded cDNA",
                         MaterialKind.MOLECULAR,state=second_strand_scene())
    graph.react("second_strand","Synthesize the second cDNA strand (16 °C 150 min; 75 °C 20 min stop)",StepKind.EXTENSION,
                ((sorted_cdna,InputRole.TEMPLATE),(second_pol,InputRole.CATALYST)),(duplex,))
    carrier=graph.input("carrier_dna","human genomic DNA carrier",MaterialKind.MOLECULAR)
    transposome=graph.input("nextera_transposome","Nextera DNA Sample Preparation TDE1 transposome",MaterialKind.ADAPTER)
    tn5=graph.input("tn5","Tn5 transposase",MaterialKind.CATALYST)
    filled_strand = selected_tagmented_strand()
    tagged=graph.product("selected_tagmented","tagmented pool with a representative RT-handle/s7 end",
                         MaterialKind.MOLECULAR,state=selected_transferred_end(filled_strand),inferred=True)
    other=graph.product("other_tagmentation_products",
                        "carrier and other tagmentation fragments",
                        MaterialKind.MOLECULAR)
    graph.react("tagment","INFERRED — selected end geometry after TDE1 tagmentation of cDNA and carrier",
                StepKind.TAGMENTATION,
                ((duplex,InputRole.TEMPLATE),(carrier,InputRole.SPIKE_IN),
                 (transposome,InputRole.STRUCTURAL),(tn5,InputRole.CATALYST)),
                (tagged,other))

    binding=graph.input("dna_binding_buffer","Zymo DNA binding buffer",MaterialKind.CONDITION)
    stopped=graph.product("stopped_tagmentation","Stopped tagmentation mixture in each well",
                          MaterialKind.MOLECULAR,state=tagged.state,inferred=True)
    graph.react("stop_tagmentation","Stop tagmentation with Zymo DNA binding buffer",
                StepKind.QUENCHING,((tagged,InputRole.TEMPLATE),(other,InputRole.TEMPLATE),(binding,InputRole.CONDITION)),(stopped,))
    beads=graph.input("cleanup_beads","AMPure XP beads",MaterialKind.SELECTION)
    recovery_source = "Cao et al. bioRxiv 104844 v1, Methods, lines 916–934"
    eluent=graph.input("tagmentation_eb","16 µL Qiagen Buffer EB",MaterialKind.CONDITION,
                       source=recovery_source)
    cleaned=graph.product("cleaned_tagmented","purified tagmented DNA, selected cDNA end shown",
                           MaterialKind.MOLECULAR,state=tagged.state,inferred=True)
    waste=graph.product("cleanup_waste","material not recovered by bead purification",MaterialKind.WASTE)
    graph.react("tagmentation_cleanup","Purify stopped tagmentation products with AMPure XP and recover in buffer EB",
                StepKind.CLEANUP,
                ((stopped,InputRole.TEMPLATE),(beads,InputRole.SELECTION),(eluent,InputRole.CONDITION)),
                (cleaned,waste),changes_molecule=False,source=recovery_source)
    graph.discard(waste,"Material not recovered by the published bead cleanup; its molecular composition is unassigned.")
    graph.declare_reviewed_scope((eluent.id,), recovery_source)
    pcr_plate_input = graph.product("transferred_tagmented", "Recovered DNA in Buffer EB in the fresh PCR plate",
                                    MaterialKind.MOLECULAR, state=cleaned.state, inferred=True)
    graph.react("transfer_tagmented", "Transfer purified tagmented material to a fresh multiwell plate",
                StepKind.GENERIC, ((cleaned, InputRole.TEMPLATE),), (pcr_plate_input,),
                changes_molecule=False)
    p5=graph.input("p5_primer","indexed P5 PCR primer",MaterialKind.OLIGO,
                   state=tuple(p5_primer()))
    p7=graph.input("p7_primer","indexed P7 PCR primer",MaterialKind.OLIGO,
                   state=tuple(p7_primer()))
    polymerase=graph.input("pcr_polymerase","NEBNext High-Fidelity 2X PCR Master Mix",MaterialKind.CATALYST)
    filled=graph.product("gap_filled","PCR mix after initial extension, selected cDNA class shown",
                         MaterialKind.MOLECULAR,state=filled_strand,inferred=True)
    graph.react("initial_extension","INFERRED — fill the selected Tn5 gap during the 75 °C, 3-minute initial hold",
                StepKind.EXTENSION,
                ((pcr_plate_input,InputRole.TEMPLATE),(p5,InputRole.STRUCTURAL),(p7,InputRole.STRUCTURAL),
                 (polymerase,InputRole.CATALYST)),(filled,))
    final=final_library()
    amplified=graph.product("pcr_products","PCR-well products",MaterialKind.MOLECULAR,state=final)
    geometry=PCRGeometry.exact(
        filled.state,
        PCRPrimer("indexed P5 PCR primer",P5_TEMPLATE,anneal_nt=len(HANDLE)),
        PCRPrimer("indexed P7 PCR primer",P7_TEMPLATE,anneal_nt=len(nx.S7)),
        statement="The original 2017 preprint prints both primer templates. The recovered selected "
                  "cDNA supplies the RT handle and the initial hold fills the s7-side gap. "
                  "The drawn Nextera mosaic end is inferred. This contact does not assign primer "
                  "sites or complete removal for co-carried tagmented genomic carrier DNA.")
    graph.react("library_pcr","PCR amplifies the RT-handle/s7 fragment and adds PCR-well indexes",
                StepKind.PCR,
                ((filled,InputRole.TEMPLATE),(p5,InputRole.STRUCTURAL),
                 (p7,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST)),
                (amplified,),geometry=geometry)
    graph.annotate(DetailView("library_pcr","INFERRED — primer binding on the selected gap-filled precursor",
                             geometry.statement,state=geometry))
    other_wells = graph.input("other_pcr_wells", "Independently indexed products from other PCR wells",
                              MaterialKind.MOLECULAR, primary=True)
    pooled = graph.product("pooled_pcr", "Pooled PCR-well products", MaterialKind.MOLECULAR,
                           state=final)
    graph.react("pool_pcr", "Pool samples from the PCR wells", StepKind.POOL,
                ((amplified,InputRole.TEMPLATE),(other_wells,InputRole.TEMPLATE)),
                (pooled,), changes_molecule=False)
    pcr_beads=graph.input("pcr_cleanup_beads","AMPure XP beads (0.8 volumes)",MaterialKind.SELECTION)
    cleaned_pool = graph.product("cleaned_pcr_pool", "Purified pooled PCR products",
                                 MaterialKind.MOLECULAR, state=final)
    pcr_waste=graph.product("pcr_cleanup_waste","material not recovered by post-PCR bead purification",
                            MaterialKind.WASTE)
    graph.react("pcr_cleanup","Purify pooled PCR products with 0.8 volumes AMPure XP",
                StepKind.CLEANUP,((pooled,InputRole.TEMPLATE),(pcr_beads,InputRole.SELECTION)),
                (cleaned_pool,pcr_waste),changes_molecule=False)
    graph.discard(pcr_waste,"Material not recovered by post-PCR bead cleanup; its composition is unassigned.")
    qubit = graph.product("library_qubit", "Qubit concentration sample", MaterialKind.QC)
    page_sample = graph.product("library_page_sample", "6% TBE-PAGE visualization sample",
                                MaterialKind.QC)
    library=graph.product("library",final.name,MaterialKind.LIBRARY,state=final)
    graph.react("allocate_qc", "Allocate separate samples for concentration and size checks",
                StepKind.SPLIT, ((cleaned_pool,InputRole.TEMPLATE),), (library,qubit,page_sample),
                changes_molecule=False)
    qc_source = "Selected 2017 preprint Methods, post-PCR library recovery."
    for key, aliquot, assay_label, result_label in (
        ("qubit", qubit, "Invitrogen Qubit", "Library concentration"),
        ("page", page_sample, "6% TBE-PAGE", "Diagnostic library gel profile"),
    ):
        assay = graph.input(key + "_assay", assay_label, MaterialKind.CONDITION, source=qc_source)
        result = graph.product(key + "_result", result_label, MaterialKind.QC)
        graph.react("measure_" + key, "Measure " + result_label.lower(), StepKind.GENERIC,
                    ((aliquot, InputRole.TEMPLATE), (assay, InputRole.CONDITION)), (result,),
                    changes_molecule=False, source=qc_source)
        graph.mark_terminal(Terminal(result.id, Disposition.QC, "Independent analytical material."))
        graph.declare_reviewed_scope((assay.id, "measure_" + key), qc_source)
    lengths={"Read 1":18,"Index 1 (i7)":10,"Index 2 (i5)":10,"Read 2":52}
    run_source = "Cao et al. 2017 preprint Methods and study ENA run metadata for the two-level library."
    instrument = graph.input("nextseq", "NextSeq 500 for the selected two-level RNA acquisition",
                             MaterialKind.CONDITION, source=run_source)
    loaded = graph.product("nextseq_library", "QC-retained library presented on the NextSeq 500",
                           MaterialKind.LIBRARY, state=library.state)
    graph.react("present_nextseq_library", "Present the QC-retained library for sequencing",
                StepKind.GENERIC, ((library, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope(("nextseq", "present_nextseq_library", "nextseq_library"), run_source)
    graph.sequence(loaded,SequencingPlan(
        library=final,primers=SEQ_PRIMERS,acquired_roles=tuple(lengths),
        read_lengths=lengths,
        limitation="In the original two-level design, Read 1 supplies the RT barcode and UMI. "
                   "The two PCR index reads and the RT barcode identify the cell; "
                   "Read 2 covers the transcript-derived insert.",
        read_uses={"Read 1":"extract","Index 1 (i7)":"demultiplex",
                   "Index 2 (i5)":"demultiplex","Read 2":"include"}))
    graph.declare_reviewed_scope((
        "fixed_cells","rt_primer","reverse_transcriptase","rt_stop_solution","reverse_transcribe","stop_reverse_transcription",
        "other_rt_wells","pool_rt_wells","dapi","stain_cells","facs","sort","second_strand_polymerase","second_strand",
        "carrier_dna","nextera_transposome","tn5","tagment","p5_primer","p7_primer",
        "dna_binding_buffer","stop_tagmentation","cleanup_beads","tagmentation_cleanup", "transfer_tagmented",
        "pcr_polymerase","initial_extension","library_pcr","pcr_products","other_pcr_wells","pool_pcr","pcr_cleanup_beads","pcr_cleanup","allocate_qc",
        "library"),source)
    graph.annotate(Highlight("tagmentation_cleanup","Final-article overview lists a lysis step",
        "The final Science overview (step iv, p. 1) lists second-strand synthesis, Tn5 transposition, "
        "lysis and PCR. The selected preprint Methods instead stop tagmentation with Zymo DNA binding "
        "buffer and purify on AMPure XP before PCR, with no separate lysis step. The final supplementary "
        "Methods were not available, so the published procedure may differ from the drawn preprint route."))
    return graph.require_publishable()
