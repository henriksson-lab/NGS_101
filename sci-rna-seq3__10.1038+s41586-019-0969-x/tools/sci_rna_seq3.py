"""Molecular construct model for sci-RNA-seq3 (Cao et al., 2019)."""
from __future__ import annotations

import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (AnnotationSlot, DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind,
                            Terminal)
from topology import HairpinTopology
from protocol_model import role

UMI_FEATURE = feature("umi", "umi", "random")
LIGATION_BARCODE = feature("cell_barcode_ligation", "cell_barcode", "combinatorial",
                           group="cell_barcode", part="ligation round")
RT_BARCODE = feature("cell_barcode_rt", "cell_barcode", "combinatorial",
                     group="cell_barcode", part="RT round")
I5_FEATURE = feature("sample_index_i5", "sample_index", "fixed")
I7_FEATURE = feature("sample_index_i7", "sample_index", "fixed")
FEATURES = {"UMI": UMI_FEATURE, "ligation barcode": LIGATION_BARCODE,
            "ligation barcode, read orientation": LIGATION_BARCODE,
            "barcode reverse complement": LIGATION_BARCODE, "RT barcode": RT_BARCODE,
            "i5": I5_FEATURE, "i7": I7_FEATURE,
            "i7 reverse complement": I7_FEATURE}


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    kw.setdefault("feature", FEATURES.get(name))
    return Segment(name=name, top=top, tag=tag, **kw)


HANDLE = il.TRUSEQ_READ1[-18:]
RT_BARCODE_1 = "TCCTACCAGT"
HAIRPIN_BARCODE_1 = "ACAATCAAGT"
I5_1 = "CTCCATCGAG"
I7_1 = "CCGAATCCGA"
RT1 = "CAGAGC" + "N" * 8 + RT_BARCODE_1 + "T" * 30
HAIRPIN1 = "GCTCTG" + HAIRPIN_BARCODE_1 + "U" + HANDLE + revcomp(HAIRPIN_BARCODE_1)
HAIRPIN_TOPOLOGY = HairpinTopology(
    "sci-RNA-seq3 barcoded dU hairpin", HAIRPIN1,
    first_stem_start=len("GCTCTG"),
    second_stem_start=len(HAIRPIN1) - len(HAIRPIN_BARCODE_1),
    stem_length=len(HAIRPIN_BARCODE_1), colour="var(--c-cbc)")
P5_1 = il.P5 + I5_1 + il.TRUSEQ_READ1
P7_1 = il.P7 + I7_1 + nx.S7


def rt_primer() -> list[Segment]:
    return [seg("ligation site", "CAGAGC"), seg("UMI", "U" * 8, "umi", placeholder=True),
            seg("RT barcode", RT_BARCODE_1, "cbc"), seg("dT30", "T" * 30)]


def hairpin_oligo() -> list[Segment]:
    """Representative adaptor; the final arm is derived, never transcribed twice."""
    return [seg("6-nt overhang", "GCTCTG"),
            seg("ligation barcode", HAIRPIN_BARCODE_1, "cbc"),
            seg("dU", "U", "w1", placeholder=True), seg("Read 1 handle", HANDLE, "r1"),
            seg("barcode reverse complement", revcomp(HAIRPIN_BARCODE_1), "cbc")]


def p5_primer() -> list[Segment]:
    return [seg("P5", il.P5, "p5"), seg("i5", I5_1, "cbc"),
            seg("TruSeq Read 1", il.TRUSEQ_READ1, "r1")]


def p7_primer() -> list[Segment]:
    return [seg("P7", il.P7, "p7"), seg("i7", I7_1, "cbc"), seg("s7", nx.S7, "s7")]


def rt_scene() -> Scene:
    mrna=[seg("RNA body","X"*28,placeholder=True),seg("poly(A)","A"*30)]
    sc=Scene(); sc.strand("mRNA",mrna,label="mRNA")
    sc.anneal("RT primer",rt_primer(),to="mRNA",pair=("dT30","poly(A)"),label="barcoded RT primer",mod5="p")
    sc.arrow("RT primer","reverse transcriptase"); return sc


def first_strand() -> Construct:
    return Construct([*rt_primer(),seg("antisense cDNA","X"*34,placeholder=True)],name="sci-RNA-seq3 first strand")


def ligation_scene() -> Scene:
    target=first_strand(); hp=hairpin_oligo()
    sc=Scene(); sc.strand("first strand",list(target),label="first strand",mod5="p")
    sc.anneal("hairpin",hp,to="first strand",pair=("6-nt overhang","ligation site"),
              label="hairpin adaptor",unpaired=("ligation barcode","dU","Read 1 handle","barcode reverse complement"))
    sc.ligation_end("first strand","ligation site",kind="splinted",polarity="5-prime",
                    owner="substrate",text="5′-phosphate at the ligation nick")
    sc.ligation_end("hairpin","barcode reverse complement",kind="splinted",
                    polarity="3-prime",owner="adapter",text="hairpin 3′-OH at the ligation nick")
    sc.mark("hairpin","6-nt overhang","splints the ligation nick"); return sc


def ligated_scene() -> Scene:
    product = ligated_product()
    sc = Scene(); sc.strand("product", list(product), label="ligated strand")
    sc.junction("product", "barcode reverse complement", "ligation site")
    return sc


def ligated_product() -> Construct:
    return Construct([*hairpin_oligo(),*list(first_strand())],name="hairpin-ligated sci-RNA-seq3 cDNA")


def user_cut_parts() -> tuple[list[Segment], Segment, list[Segment]]:
    parts = list(ligated_product())
    (site,) = (i for i, part in enumerate(parts) if part.name == "dU" and part.top == "U")
    return parts[:site], parts[site], parts[site + 1:]


def user_cleaved_tagmented(insert_nt: int=34) -> Construct:
    """Representative PCR-bearing strand after USER opening and the initial hold."""
    _, _, retained = user_cut_parts()
    return Construct([
        *retained[:-1],
        seg("antisense cDNA","X"*insert_nt,placeholder=True),
        seg("mosaic end reverse complement",nx.ME_RC,"me",inferred=True),
        seg("s7 reverse complement",nx.S7_RC,"s7")],
        name="USER-opened and gap-filled sci-RNA-seq3 strand")


def selected_tagmented_scene(filled: Construct, *, opened: bool, gap_filled: bool = False) -> Scene:
    *read1_end, insert, mosaic, s7 = filled
    shared = seg("paired transcript cDNA", insert.top[:-nx.TAGMENTATION_GAP], placeholder=True)
    gap = seg("target segment across the stagger", insert.top[-nx.TAGMENTATION_GAP:],
              placeholder=True, inferred=True)
    distal = [shared, gap, mosaic, s7]
    detached, removed, _ = user_cut_parts()
    prefix = [] if opened else [*detached, removed]
    top = [*prefix, *read1_end, *(distal if gap_filled else [shared])]
    scene = Scene()
    scene.strand("adapter-bearing cDNA", top, label="representative hairpin/cDNA strand",
                 mod5="P" if opened else "", mod3="OH")
    scene.anneal("s7 side", complement_segments(distal), to="adapter-bearing cDNA",
                 pair=(shared.name + "'", shared.name),
                 label="INFERRED — regional strand bearing the transferred s7 adapter")
    if not opened:
        scene.mark("adapter-bearing cDNA", "dU", "USER cleavage site")
    if not gap_filled:
        scene.mark("s7 side", gap.name + "'", f"{nx.TAGMENTATION_GAP}-nt stagger")
    return scene


def excised_hairpin_arm():
    excised, _, _ = user_cut_parts()
    scene = Scene()
    scene.strand("detached arm", excised, mod3="P", label="covalently detached hairpin arm")
    return scene


SEQ_PRIMERS=(sp.TRUSEQ["R1"],sp.NEXTERA["I1"],sp.TRUSEQ["I2"],sp.NEXTERA["R2"])
READ_LENGTHS={"Read 1":34,"Index 1 (i7)":10,"Index 2 (i5)":10,"Read 2":52}


def final_library(insert_nt: int=34) -> Construct:
    pre=user_cleaved_tagmented(insert_nt)
    lib=Construct([
        seg("P5",il.P5,"p5"),seg("i5",I5_1,"cbc"),seg("TruSeq Read 1",il.TRUSEQ_READ1,"r1"),
        *list(pre)[1:],seg("i7 reverse complement",revcomp(I7_1),"cbc"),
        seg("P7 reverse complement",il.P7_RC,"p7")],name="sci-RNA-seq3 sequencing library")
    problems=sp.verify(lib,SEQ_PRIMERS)
    if problems: raise ValueError("invalid final sci-RNA-seq3 construct: "+"; ".join(problems))
    return lib


def primer_landings(lib: Construct|None=None):
    lib=lib or final_library(); out=[]
    for p in SEQ_PRIMERS:
        h=sp.locate(lib,p)
        if h is None: raise ValueError(f"{p.name} does not land on {lib.name}")
        out.append((p,h))
    return out


def read1_layout() -> list[tuple[str,str]]:
    spans=sp.feature_spans(final_library(),SEQ_PRIMERS,{"Read 1":34})
    by_id={x.feature.id:(x.cycles,x.feature.label) for x in spans}
    return [by_id["cell_barcode_ligation"],("11–16","CAGAGC"),
            by_id["umi"],by_id["cell_barcode_rt"]]


def protocol_graph() -> ProtocolGraph:
    source="Defining source: https://doi.org/10.1038/s41586-019-0969-x"
    graph=ProtocolGraph("sci-RNA-seq3",authority=source)
    nuclei=graph.input("fixed_nuclei","fixed permeabilized nuclei",MaterialKind.BIOLOGICAL,
                       primary=True)
    rt_oligo=graph.input("rt_primer","5-prime-phosphorylated barcoded RT primer",
                         MaterialKind.OLIGO,state=tuple(rt_primer()))
    rt=graph.input("reverse_transcriptase",
                   "SuperScript IV reverse transcriptase (Invitrogen); 4-55 C gradient",
                   MaterialKind.CATALYST)
    first=graph.product("first_strand",first_strand().name,MaterialKind.MOLECULAR,
                        state=first_strand())
    graph.react("reverse_transcribe","Install the RT barcode and UMI in situ",
                StepKind.REVERSE_TRANSCRIPTION,
                ((nuclei,InputRole.TEMPLATE),(rt_oligo,InputRole.STRUCTURAL),
                 (rt,InputRole.CATALYST)),(first,))
    dilution_buffer = graph.input("rt_well_dilution_buffer", "Nuclei dilution buffer added after RT",
                                  MaterialKind.CONDITION)
    diluted_rt_well = graph.product("diluted_rt_well", "RT-indexed nuclei after in-well dilution",
                                    MaterialKind.MOLECULAR, state=first.state)
    graph.react("dilute_rt_well", "Dilute the indexed RT well before combining nuclei",
                StepKind.GENERIC, ((first, InputRole.TEMPLATE), (dilution_buffer, InputRole.CONDITION)),
                (diluted_rt_well,), changes_molecule=False)
    other_rt_state = Scene()
    other_rt_state.strand("other RT well nuclei", [
        role("Nuclei with independently RT-indexed cDNA; other barcode members unassigned"),
    ])
    other_rt_wells = graph.input("other_rt_wells", "Nuclei with independently RT-indexed cDNA from other wells",
                                  MaterialKind.MOLECULAR, state=other_rt_state, primary=True)
    rt_pool_view = Scene()
    rt_pool_view.strand("selected RT well cDNA", diluted_rt_well.state.segments)
    rt_pool_view.strand("other RT well nuclei", other_rt_wells.state.strands["other RT well nuclei"].segs)
    rt_pool = graph.product("rt_nuclei_pool", "Pool of RT-indexed nuclei",
                            MaterialKind.MOLECULAR, state=rt_pool_view)
    graph.react("pool_rt_wells", "Pool nuclei from the first indexing plates",
                StepKind.POOL, ((diluted_rt_well,InputRole.TEMPLATE),(other_rt_wells,InputRole.TEMPLATE)),
                (rt_pool,), changes_molecule=False)
    recovery_buffer = graph.input("rt_recovery_buffer", "Nuclei wash buffer for resuspension after pelleting",
                                  MaterialKind.CONDITION)
    recovered = graph.product("recovered_rt_nuclei", "Recovered RT-indexed nuclei resuspended for ligation",
                              MaterialKind.MOLECULAR, state=rt_pool.state)
    supernatant = graph.product("rt_nuclei_supernatant", "Excluded supernatant after nuclei recovery",
                               MaterialKind.WASTE)
    graph.react("recover_rt_nuclei", "Pellet the pooled nuclei and resuspend them",
                StepKind.CLEANUP,
                ((rt_pool,InputRole.TEMPLATE),(recovery_buffer,InputRole.CONDITION)),
                (recovered,supernatant))
    graph.discard(supernatant, "Excluded during pellet recovery; exact carryover open.")
    ligation_well = graph.product("ligation_well_input", "Nuclei allocated to one hairpin ligation well",
                                   MaterialKind.MOLECULAR, state=recovered.state)
    other_ligation_wells = graph.product("other_ligation_wells", "Nuclei allocated to the other ligation wells",
                                          MaterialKind.MOLECULAR)
    graph.react("redistribute_for_ligation", "Redistribute pooled nuclei to the hairpin-indexing plates",
                StepKind.SPLIT, ((recovered,InputRole.TEMPLATE),),
                (ligation_well,other_ligation_wells), changes_molecule=False)
    graph.mark_terminal(Terminal(other_ligation_wells.id, Disposition.UNRESOLVED,
                                 "Other wells are outside this representative ligation lineage."))
    hairpin=graph.input("hairpin_adapter","barcoded dU hairpin adapter",
                        MaterialKind.ADAPTER,state=tuple(hairpin_oligo()))
    ligase=graph.input("dna_ligase",
                       "T4 DNA ligase (NEB) with betaine and PEG 8000; 16 C, 3 h",
                       MaterialKind.CATALYST)
    ligated=graph.product("ligated_cdna",ligated_product().name,MaterialKind.MOLECULAR,
                          state=ligated_product())
    ligation_geometry=AdapterLigationGeometry.known(
        "splinted",ligation_scene(),
        statement="The defining supplement prints the complementary six-base splint, phosphorylated RT-primer end and hairpin adapter.")
    graph.react("hairpin_ligation","Add the second well barcode through the hairpin splint",
                StepKind.LIGATION,
                ((ligation_well,InputRole.TEMPLATE),(hairpin,InputRole.STRUCTURAL),
                 (ligase,InputRole.CATALYST)),(ligated,),geometry=ligation_geometry)
    recovery_source = "Cao et al. 2019, Methods, nuclei redistribution before second-strand synthesis"
    other_ligation_state = Scene()
    other_ligation_state.strand("other hairpin-indexed wells", [
        role("Nuclei with independently ligated hairpins; other barcode members unassigned"),
    ])
    peers = graph.input("other_hairpin_wells", "Nuclei from the other hairpin ligation wells",
                        MaterialKind.MOLECULAR, state=other_ligation_state, source=recovery_source)
    ligation_pool_view = Scene()
    ligation_pool_view.strand("selected hairpin-indexed cDNA", ligated.state.segments)
    ligation_pool_view.strand("other hairpin-indexed wells",
                              peers.state.strands["other hairpin-indexed wells"].segs)
    ligation_pool = graph.product("ligation_pool", "Pool of hairpin-indexed nuclei",
                                  MaterialKind.MOLECULAR, state=ligation_pool_view)
    graph.react("pool_ligation_wells", "Pool nuclei from the hairpin ligation wells",
                StepKind.POOL, ((ligated, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)),
                (ligation_pool,), changes_molecule=False)
    recovery = graph.input("ligation_recovery", "Nuclei dilution and wash buffers and Flowmi strainers",
                           MaterialKind.SELECTION)
    filtered = graph.product("filtered_ligation_pool", "Washed and filtered hairpin-indexed nuclei",
                             MaterialKind.MOLECULAR, state=ligation_pool.state)
    removed = graph.product("ligation_recovery_removed", "Removed liquids and strainer-retained material",
                            MaterialKind.WASTE)
    graph.react("recover_ligation_pool", "Pellet, wash and filter the pooled nuclei",
                StepKind.CLEANUP,
                ((ligation_pool, InputRole.TEMPLATE), (recovery, InputRole.SELECTION)),
                (filtered, removed), changes_molecule=False)
    graph.discard(removed, "Excluded from the recovered and filtered nuclei.")
    second_strand_well = graph.product("second_strand_well", "Nuclei in one second-strand well",
                                       MaterialKind.MOLECULAR, state=filtered.state)
    other_wells = graph.product("other_second_strand_wells", "Nuclei in other second-strand wells",
                                MaterialKind.MOLECULAR)
    graph.react("redistribute_for_second_strand", "Allocate the recovered nuclei to second-strand wells",
                StepKind.SPLIT, ((filtered, InputRole.TEMPLATE),),
                (second_strand_well, other_wells), changes_molecule=False)
    graph.mark_terminal(Terminal(other_wells.id, Disposition.UNRESOLVED,
                                 "The graph follows one representative second-strand well."))
    graph.declare_reviewed_scope(
        (peers.id, "pool_ligation_wells", recovery.id, "recover_ligation_pool",
         "redistribute_for_second_strand"), recovery_source)
    # The Methods name only the NEB mRNA Second Strand Synthesis buffer and enzyme;
    # no separate second-strand primer is printed, so none is declared.
    second_pol=graph.input("second_strand_enzyme",
                           "NEB mRNA Second Strand Synthesis enzyme and buffer; 16 C, 180 min",
                           MaterialKind.CATALYST)
    duplex=graph.product("double_stranded_cdna","double-stranded hairpin-ligated cDNA",
                         MaterialKind.MOLECULAR,state=ligated_product())
    graph.react("second_strand","Synthesize the second cDNA strand",StepKind.EXTENSION,
                ((second_strand_well,InputRole.TEMPLATE),(second_pol,InputRole.CATALYST)),(duplex,))
    transposome=graph.input("n7_transposome","N7 adapter of i7-only TDE1 (Illumina)",
                            MaterialKind.ADAPTER)
    tn5=graph.input("tn5","Tn5 of i7-only TDE1 (62.5 nM) in Nextera TD buffer; 55 C, 5 min",
                    MaterialKind.CATALYST)
    selected = user_cleaved_tagmented()
    tagged=graph.product("tagmented_cdna","N7-tagmented pool with a representative hairpin cDNA",
                         MaterialKind.MOLECULAR,state=selected_tagmented_scene(selected, opened=False),inferred=True)
    tag_waste=graph.product("tagment_waste",
                            "candidate tagmentation fragments lacking the hairpin end",
                            MaterialKind.WASTE)
    graph.react("tagment","INFERRED — selected end geometry after N7-only tagmentation",
                StepKind.TAGMENTATION,
                ((duplex,InputRole.TEMPLATE),(transposome,InputRole.STRUCTURAL),
                 (tn5,InputRole.CATALYST)),(tagged,tag_waste))
    graph.mark_terminal(Terminal(tag_waste.id,Disposition.UNRESOLVED,
        "No separation of fragments lacking the hairpin end is described; they co-purify "
        "on AMPure beads and enter PCR, where they lack the Read 1 handle bound by the P5 primer."))
    recovery_source = "Cao et al. (2019), sci-RNA-seq3 Methods, tagmentation paragraph"
    stop_buffer = graph.input("tagment_stop_buffer", "Zymo DNA binding buffer",
                              MaterialKind.CONDITION, source=recovery_source)
    stopped = graph.product("stopped_tagmentation", "Tagmented cDNA in the stopped mixture",
                            MaterialKind.MOLECULAR, state=tagged.state, inferred=True)
    graph.react("stop_tagmentation", "Stop tagmentation with DNA binding buffer",
                StepKind.QUENCHING, ((tagged, InputRole.TEMPLATE),
                                     (stop_buffer, InputRole.CONDITION)),
                (stopped,), source=recovery_source)
    beads = graph.input("ampure_tagment", "1.5× AMPure XP beads", MaterialKind.SELECTION)
    bound=graph.product("bead_bound_tagmented","bead-bound tagmented cDNA",
                        MaterialKind.MOLECULAR,state=tagged.state,inferred=True)
    tag_sup=graph.product("tagment_supernatant","AMPure supernatant and washes",
                          MaterialKind.WASTE)
    graph.react("tagment_cleanup","Purify the stopped reaction on AMPure beads",
                StepKind.CLEANUP,((stopped,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),
                (bound,tag_sup))
    graph.discard(tag_sup,"supernatant and washes removed from the beads")
    user=graph.input("user_enzyme","USER enzyme (NEB) in the bead elution; 37 C, 15 min",
                     MaterialKind.CATALYST)
    opened=graph.product("opened_cdna","USER-opened cDNA with the distal gap still present",
                         MaterialKind.MOLECULAR,state=selected_tagmented_scene(selected, opened=True),inferred=True)
    released=graph.product("released_hairpin_arm","covalently detached hairpin arm after dU excision",
                           MaterialKind.MOLECULAR,state=excised_hairpin_arm())
    graph.react("user_digest","Open the hairpin at dU with USER",StepKind.DIGESTION,
                ((bound,InputRole.TEMPLATE),(user,InputRole.CATALYST)),(opened,released))
    graph.annotate(DetailView(released.id,"Hairpin arm cleaved from the cDNA",
        "USER excises the dU. The two new ends are 3′ phosphate on the detached arm and 5′ phosphate on the cDNA. "
        "The arm stays in the eluate.",slot=AnnotationSlot.AFTER_WORKFLOW))
    elution = graph.input("post_user_elution_buffer", "Additional elution buffer after USER",
                          MaterialKind.CONDITION, source=recovery_source)
    eluate = graph.product("post_user_eluate", "Recovered cDNA and released hairpin arm",
                           MaterialKind.MOLECULAR, state=opened.state, inferred=True)
    residual_beads = graph.product("post_user_beads", "Excluded AMPure beads",
                                   MaterialKind.WASTE)
    graph.react("transfer_user_eluate", "Remove AMPure beads and transfer the USER eluate",
                StepKind.CLEANUP, ((opened, InputRole.TEMPLATE), (released, InputRole.TEMPLATE),
                                   (elution, InputRole.CONDITION)), (eluate, residual_beads),
                source=recovery_source)
    graph.discard(residual_beads, "Magnet-retained beads. Member-specific carryover is unassigned.")
    graph.declare_reviewed_scope(("tagment_stop_buffer", "stop_tagmentation",
                                  "post_user_elution_buffer", "transfer_user_eluate"),
                                 recovery_source)
    p5=graph.input("p5_primer","indexed P5 PCR primer",MaterialKind.OLIGO,
                   state=tuple(p5_primer()))
    p7=graph.input("p7_primer","indexed P7 PCR primer",MaterialKind.OLIGO,
                   state=tuple(p7_primer()))
    pcr_source = "Cao et al. 2019, Methods, per-well PCR amplification"
    pcr_mix = graph.input("pcr_master_mix", "20 µL NEBNext High-Fidelity 2× PCR Master Mix per well",
                          MaterialKind.MOLECULAR, source=pcr_source)
    polymerase = graph.product("pcr_polymerase", "Polymerase in the NEBNext master mix",
                               MaterialKind.CATALYST)
    nucleotides = graph.product("pcr_dntps", "Nucleotides in the same NEBNext master mix",
                                MaterialKind.MOLECULAR)
    graph.react("describe_pcr_mix", "Identify components of the one PCR master mix",
                StepKind.GENERIC, ((pcr_mix, InputRole.TEMPLATE),), (polymerase, nucleotides),
                changes_molecule=False, source=pcr_source)
    filled=graph.product("gap_filled","PCR mix after initial extension, selected cDNA class shown",
                         MaterialKind.MOLECULAR,state=selected_tagmented_scene(selected, opened=True, gap_filled=True),
                         chemical_state=selected,inferred=True)
    graph.react("initial_extension","INFERRED — fill the selected Tn5 gap during the 72 °C, 5-minute initial hold",
                StepKind.EXTENSION,
                ((eluate,InputRole.TEMPLATE),(p5,InputRole.STRUCTURAL),(p7,InputRole.STRUCTURAL),
                 (polymerase,InputRole.CATALYST),(nucleotides,InputRole.STRUCTURAL)),(filled,))
    final=final_library()
    amplified=graph.product("amplified_library","per-well PCR product",MaterialKind.MOLECULAR,
                            state=final)
    geometry=PCRGeometry.exact(
        filled.chemical_state,
        PCRPrimer("indexed P5 PCR primer",P5_1,anneal_nt=len(HANDLE)),
        PCRPrimer("indexed P7 PCR primer",P7_1,anneal_nt=len(nx.S7)),
        statement="The published primer orders locate both binding sites on paired descendants of the selected filled precursor.")
    graph.react("library_pcr","Add the PCR-well i5/i7 pair in 12–14 cycles",StepKind.PCR,
                ((filled,InputRole.TEMPLATE),(p5,InputRole.STRUCTURAL),
                 (p7,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST),(nucleotides,InputRole.STRUCTURAL)),
                (amplified,),geometry=geometry)
    graph.annotate(DetailView("library_pcr","INFERRED — primer binding on the selected gap-filled precursor",
                             geometry.statement,state=geometry))
    peer_pcr_state = Scene()
    peer_pcr_state.strand("other wells", [
        role("Other indexed libraries; independent molecules, exact well members unassigned"),
    ], label="Separate library contributions")
    peers = graph.input("other_pcr_wells", "Other independently indexed PCR well products",
                        MaterialKind.MOLECULAR, state=peer_pcr_state)
    pool_view = Scene.duplex(amplified.state.segments, label="Representative selected indexed duplex")
    pool_view.strand("other wells", peers.state.strands["other wells"].segs,
                     label="Separate library contributions")
    pooled = graph.product("pcr_pool", "Pool of the indexed PCR well products",
                           MaterialKind.MOLECULAR, state=pool_view)
    graph.react("pool_pcr_wells", "Pool the separately indexed PCR products", StepKind.POOL,
                ((amplified, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)),
                (pooled,), changes_molecule=False)
    final_beads=graph.input("ampure_final","0.8 volumes AMPure XP",
                            MaterialKind.SELECTION)
    library=graph.product("library",final.name,MaterialKind.LIBRARY,state=pooled.state)
    final_sup=graph.product("pcr_supernatant","0.8x AMPure supernatant and washes",
                            MaterialKind.WASTE)
    graph.react("final_cleanup","Purify the indexed pool with 0.8× AMPure",StepKind.CLEANUP,
                ((pooled,InputRole.TEMPLATE),(final_beads,InputRole.SELECTION)),
                (library,final_sup))
    graph.discard(final_sup,"supernatant and washes removed from the beads")
    qc_source = "Cao et al. 2019, Methods, post-PCR library recovery and sequencing"
    qubit = graph.product("library_qubit", "Qubit concentration sample",
                          MaterialKind.QC, state=library.state)
    page_sample = graph.product("library_page", "TBE-PAGE visualization sample",
                                MaterialKind.QC, state=library.state)
    retained = graph.product("retained_library", "Purified library retained for sequencing",
                             MaterialKind.LIBRARY, state=library.state)
    graph.react("allocate_final_qc", "Withdraw separate aliquots for concentration and gel QC",
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (qubit, page_sample, retained),
                changes_molecule=False, source=qc_source)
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
    graph.declare_reviewed_scope(("allocate_final_qc", retained.id), qc_source)
    run_source = "Cao et al. 2019, defining Multiplex library preparation Methods."
    instrument = graph.input("novaseq", "Illumina NovaSeq used for the pooled experiment",
                             MaterialKind.CONDITION, source=run_source)
    loaded = graph.product("novaseq_library", "QC-retained sci-RNA-seq3 library presented to NovaSeq",
                           MaterialKind.LIBRARY, state=retained.state)
    graph.react("present_novaseq_library", "Present the retained indexed pool for NovaSeq acquisition",
                StepKind.GENERIC, ((retained, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope(("novaseq", "present_novaseq_library", "novaseq_library"), run_source)
    graph.sequence(loaded,SequencingPlan(
        library=final,primers=SEQ_PRIMERS,acquired_roles=tuple(READ_LENGTHS),
        read_lengths=READ_LENGTHS,
        limitation="Read 1 carries the RT and hairpin-ligation barcodes and the UMI. "
                   "The i5 and i7 reads identify the PCR well. Published lengths are raw instrument "
                   "cycles. Adapter clipping with Trim Galore "
                   "precedes alignment. Duplicate removal uses the read-2 end coordinate with "
                   "the UMI, RT index and ligation index.",
        read_uses={"Read 1":"extract", "Index 1 (i7)":"demultiplex",
                   "Index 2 (i5)":"demultiplex", "Read 2":"include"}))
    graph.annotate(SourceDiscrepancy(
        "hairpin_adapter","Internal hairpin modification",
        (SourceClaim("2019 Methods ligation paragraph (PMC6434952 JATS line 180)","/dideoxyU/"),
         SourceClaim("Supplementary Table S11 (sc_ligation_1 onward) and author sci3_primer_sequences_plate.xls","/ideoxyU/")),
        model_choice="The model uses the explicit oligo lists' /ideoxyU/ as a cleavable dU.",
        evidence="Both per-oligo lists print /ideoxyU/, and the Methods open the hairpin with USER enzyme after tagmentation.",
        uncertainty="The intended chemical specification behind the Methods wording is not independently confirmed."))
    graph.annotate(SourceDiscrepancy(
        "hairpin_ligation","Paragraph openings in the Methods appear swapped",
        (SourceClaim("2019 Methods (PMC6434952 JATS line 180)","the hairpin-ligation paragraph opens 'After ligation reaction'"),
         SourceClaim("2019 Methods (PMC6434952 JATS line 182)","the second-strand paragraph opens 'After RT reaction'")),
        model_choice="The model orders RT, pooled hairpin ligation, then pooled second-strand synthesis.",
        evidence="The ligation paragraph redistributes nuclei into ligation wells and the following paragraph redistributes them for second-strand synthesis; ligation of the hairpin to the RT primer requires prior RT.",
        uncertainty="The printed openings read as transposed labels; the source does not state this itself."))
    graph.declare_reviewed_scope((
        "fixed_nuclei","rt_primer","reverse_transcriptase","reverse_transcribe",
        "rt_well_dilution_buffer","dilute_rt_well","other_rt_wells","pool_rt_wells","rt_recovery_buffer","recover_rt_nuclei","redistribute_for_ligation",
        "hairpin_adapter","dna_ligase","hairpin_ligation",
        "second_strand_enzyme","second_strand","n7_transposome","tn5","tagment",
        "ampure_tagment","tagment_cleanup",
        "user_enzyme","user_digest","p5_primer","p7_primer","pcr_master_mix","describe_pcr_mix","initial_extension",
        "library_pcr","other_pcr_wells","pool_pcr_wells","ampure_final","final_cleanup","library"),source)
    return graph.require_publishable()
