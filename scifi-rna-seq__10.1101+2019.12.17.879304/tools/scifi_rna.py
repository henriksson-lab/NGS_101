"""Molecular construct model for scifi-RNA-seq (Datlinger et al., Nature Methods 2021)."""
from __future__ import annotations

import illumina as il
import nextera as nx
import rt
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from assembly_geometry import pcr_product
from protocol_graph import (AnnotationSlot, Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind)

UMI_FEATURE = feature("umi", "umi", "random")
ROUND1_FEATURE = feature("cell_barcode_round1", "cell_barcode", "combinatorial",
                         group="cell_barcode", part="RT plate")
ROUND2_FEATURE = feature("cell_barcode_round2", "cell_barcode", "combinatorial",
                         group="cell_barcode", part="bead")
I7_FEATURE = feature("sample_index_i7", "sample_index", "fixed")
FEATURES = {"UMI": UMI_FEATURE, "round-1 barcode": ROUND1_FEATURE,
            "round-2 bead barcode": ROUND2_FEATURE, "i7 index read": I7_FEATURE}


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    kw.setdefault("feature", FEATURES.get(name))
    return Segment(name=name, top=top, tag=tag, **kw)


RT_BARCODE_EXAMPLE = "AGTGATTAGCA"
P7_INDEX_READ = "TAAGGCGA"
BRIDGE = "CGTCGTGTAGGGAAAGAGTGTGACGCTGCCGACGA"
PARTIAL_P5 = il.P5[:22]


def rt_primer() -> list[Segment]:
    return [seg("TruSeq Read 1", il.TRUSEQ_READ1, "r1"),
            seg("UMI", "N" * 8, "umi", placeholder=True), seg("fixed N", "A"),
            seg("round-1 barcode", "B" * 11, "cbc", placeholder=True),
            seg("fixed V", "A"), seg("poly(T)", "T" * 30),
            seg("V", "V", placeholder=True), seg("N", "N")]


# The gel-bead oligo appears only in the published article's Extended Data Fig. 3a
# (article PDF page 16, an image-only page): 5'-AATGATACGGCGACCACCGAGATCTACAC
# [10x_round2]TCGTCGGCAGCGTC, read from the rendered page. The page's OCR twin garbles
# the s5 part (e.g. "ICGTCGGCAGCOTC"), so the text guard cannot match it.
SOURCE_OLIGO_EXCEPTIONS = {
    "bead_oligo": ("Printed only as an image: published Extended Data Fig. 3a "
                   "(s41592-021-01153-z.pdf page 16, 'Gel Bead Oligo Primer with 737k "
                   "possible microfluidic barcodes (16b)') shows 5'-AATGATACGGCGACCACC"
                   "GAGATCTACAC[10x_round2]TCGTCGGCAGCGTC; verified on the rendered page "
                   "because the OCR text twin misreads the s5 bases."),
}


def bead_oligo() -> list[Segment]:
    return [seg("P5", il.P5, "p5"),
            seg("round-2 bead barcode", "C" * 16, "cbc", placeholder=True),
            seg("s5", nx.S5, "s5")]


def bridge_oligo() -> list[Segment]:
    return [seg("RT-primer bridge", BRIDGE[:21]), seg("bead bridge", BRIDGE[21:])]


def ligation_scene() -> Scene:
    """Bridge-enforced nick ligation between bead and phosphorylated RT oligos."""
    primer = rt_primer()
    joined = [*bead_oligo(),
              seg("Read-1 bridge site", il.TRUSEQ_READ1[:21], "r1"),
              seg("Read-1 remainder", il.TRUSEQ_READ1[21:], "r1"), *primer[1:]]
    sc = Scene()
    sc.strand("product", joined, label="bead + RT primer")
    sc.anneal("bridge", bridge_oligo(), to="product",
              pair=("RT-primer bridge", "Read-1 bridge site"), label="3'-ddC bridge",
              above=True)
    # The named pair fixes the 21-nt register; the adjacent 14 nt necessarily cover s5
    # because BRIDGE is the reverse complement of s5 + the first 21 nt of Read 1.
    if revcomp(BRIDGE) != nx.S5 + il.TRUSEQ_READ1[:21]:
        raise ValueError("bridge no longer joins s5 directly to TruSeq Read 1")
    sc.junction("product", "s5", "Read-1 bridge site")
    return sc


def ligation_ready_scene() -> Scene:
    sc=Scene();sc.strand("bead oligo",bead_oligo(),label="gel-bead oligo")
    sc.strand("RT primer",rt_primer(),label="phosphorylated RT primer",mod5="p")
    sc.strand("bridge",bridge_oligo(),label="3-prime-ddC bridge",mod3="ddC")
    sc.ligation_end("bead oligo","s5",kind="splinted",polarity="3-prime",
                    owner="adapter",text="bead s5 3′-OH at the nick")
    sc.ligation_end("RT primer","TruSeq Read 1",kind="splinted",polarity="5-prime",
                    owner="substrate",text="RT-primer 5′ phosphate at the nick")
    return sc


def ligated_first_strand(insert_nt: int = 28) -> Construct:
    return Construct([
        *bead_oligo(), *rt_primer(),
        seg("cDNA", "X" * insert_nt, placeholder=True),
        seg("untemplated C", "CCC"),
    ], name="scifi-RNA ligated first strand")


def rt_first_strand(insert_nt: int = 28) -> Construct:
    return Construct([*rt_primer(),seg("cDNA","X"*insert_nt,placeholder=True),
                      seg("untemplated C","CCC")],name="round-1-barcoded first strand")


def tso_oligo() -> list[Segment]:
    """Supplementary Table 1 TSO; its printed rGrGrG kept as three RNA G residues."""
    return [seg("SMART handle", rt.SMART_HANDLE, "tso"), seg("GAAT", "GAAT"),
            seg("rGrGrG", "/rG//rG//rG/", placeholder=True, length_bp=3)]


def indexed_p7_primer() -> Construct:
    """Supplementary Table 1 P7-001...P7-016: P7 + 8-nt i7 window + s7."""
    return Construct([seg("P7", il.P7, "p7"),
                      seg("i7 index", "N" * len(P7_INDEX_READ), "cbc", placeholder=True,
                          feature=I7_FEATURE),
                      seg("s7", nx.S7, "s7")], name="scifi-RNA indexed P7 primer")


def i7_transposome_adapter() -> Scene:
    """Supplementary Table 1 Tn5-bottom_Read2N annealed to [5Phos] Tn5-top_ME."""
    sc = Scene()
    sc.strand("Read2N", [seg("s7", nx.S7, "s7"), seg("mosaic end", nx.ME, "me")],
              label="Tn5-bottom_Read2N")
    sc.anneal("ME", [seg("mosaic end reverse complement", nx.ME_RC, "me")], to="Read2N",
              pair=("mosaic end reverse complement", "mosaic end"), label="Tn5-top_ME",
              mod5="p")
    return sc


def tso_scene(insert_nt: int = 28) -> Scene:
    first = ligated_first_strand(insert_nt)
    tso = tso_oligo()
    sc = Scene()
    sc.strand("first", list(first), label="first-strand cDNA")
    sc.anneal("TSO", tso, to="first", pair=("rGrGrG", "untemplated C"), label="TSO")
    sc.arrow("TSO", "template switching; then TSO-primer enrichment")
    return sc


INDEX2_FROM_P5 = sp.custom(
    "Index 2 (i5)", "flow-cell P5 oligo (forward-strand workflow)", il.P5,
    "Illumina forward-strand indexed sequencing",
    "The bead barcode occupies the i5 position immediately after P5.")
SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.NEXTERA["I1"], INDEX2_FROM_P5, sp.NEXTERA["R2"])


def final_library(insert_nt: int = 28) -> Construct:
    """Selected bead-end/i7-Tn5 product after partial-P5/P7 PCR."""
    lib = Construct([
        seg("P5", il.P5, "p5"),
        seg("round-2 bead barcode", "C" * 16, "cbc", placeholder=True),
        seg("s5", nx.S5, "s5"), seg("TruSeq Read 1", il.TRUSEQ_READ1, "r1"),
        seg("UMI", "N" * 8, "umi", placeholder=True), seg("fixed N", "A"),
        seg("round-1 barcode", "B" * 11, "cbc", placeholder=True),
        seg("fixed V", "A"), seg("poly(T)", "T" * 30),
        seg("V", "V", placeholder=True), seg("N", "N"),
        seg("cDNA", "X" * insert_nt, placeholder=True),
        seg("mosaic end reverse complement", nx.ME_RC, "me"),
        seg("s7 reverse complement", nx.S7_RC, "s7"),
        seg("i7 index read", P7_INDEX_READ, "cbc"),
        seg("P7 reverse complement", il.P7_RC, "p7"),
    ], name="scifi-RNA-seq sequencing library")
    problems = sp.verify(lib, SEQ_PRIMERS)
    if problems:
        raise ValueError("invalid final scifi-RNA-seq construct: " + "; ".join(problems))
    return lib


def selected_tagmented_strand(insert_nt: int = 28) -> Construct:
    return Construct([
        *bead_oligo(),*rt_primer(),seg("cDNA","X"*insert_nt,placeholder=True),
        seg("mosaic end reverse complement",nx.ME_RC,"me"),
        seg("s7 reverse complement",nx.S7_RC,"s7")],
        name="scifi-RNA bead-end/i7-Tn5 fragment")


def final_scene() -> Scene:
    return Scene.duplex(list(final_library()), label="library")


def read1_layout() -> list[tuple[str, str]]:
    spans=sp.feature_spans(final_library(),SEQ_PRIMERS,{"Read 1":21})
    by_id={x.feature.id:(x.cycles,x.feature.label) for x in spans}
    return [by_id["umi"],("9","fixed N"),by_id["cell_barcode_round1"],
            ("21","fixed V")]


def protocol_graph() -> ProtocolGraph:
    source=("Defining source: Datlinger et al., Nature Methods 18:635 (2021), "
            "https://doi.org/10.1038/s41592-021-01153-z, Supplementary Table 1 and "
            "Supplementary Protocol v2021-01-25; gel-bead oligo drawn only in the "
            "article's Extended Data Fig. 3a (image)")
    graph=ProtocolGraph("scifi-RNA-seq",authority=source)
    cells=graph.input("fixed_cells","fixed permeabilized cells",MaterialKind.BIOLOGICAL,
                      primary=True)
    primer=graph.input("rt_primer","round-1 barcoded RT primer",MaterialKind.OLIGO,
                       state=tuple(rt_primer()))
    reverse_transcriptase=graph.input("reverse_transcriptase","reverse transcriptase",
                                     MaterialKind.CATALYST)
    first=graph.product("first_strand",rt_first_strand().name,MaterialKind.MOLECULAR,
                        state=rt_first_strand())
    graph.react("reverse_transcribe","Install the plate barcode and UMI by reverse transcription",
                StepKind.REVERSE_TRANSCRIPTION,
                ((cells,InputRole.TEMPLATE),(primer,InputRole.STRUCTURAL),
                 (reverse_transcriptase,InputRole.CATALYST)),(first,))
    pool_source = "Datlinger et al. published Methods, PMC7612019 lines 183–189"
    peer = graph.input("peer_wells", "Other cells or nuclei carrying first-strand cDNA from their RT wells",
                       MaterialKind.MOLECULAR, source=pool_source)
    rinse = graph.input("rt_well_recovery_rinse", "Cold PBS with 1% BSA returned from well washes",
                        MaterialKind.CONDITION, source=pool_source)
    pooled = graph.product("pooled_cdna", "Pooled cells or nuclei carrying round-1-barcoded cDNA",
                           MaterialKind.MOLECULAR, state=first.state)
    graph.react("pool", "Collect the 384-well RT preparation and its well washes in one tube",
                StepKind.POOL, ((first,InputRole.TEMPLATE),(peer,InputRole.TEMPLATE),(rinse,InputRole.CONDITION)),
                (pooled,), changes_molecule=False, source=pool_source)
    recovery = graph.input("pre_gem_recovery", "Pellet, resuspend in Ampligase buffer, filter and concentrate",
                           MaterialKind.SELECTION, source=pool_source)
    concentrated = graph.product("concentrated_rt_pool", "Concentrated cells or nuclei with round-1 cDNA",
                                 MaterialKind.MOLECULAR, state=pooled.state)
    excluded = graph.product("pre_gem_rejected", "Separated pre-GEM supernatants and excluded filter material",
                             MaterialKind.WASTE)
    graph.react("concentrate_rt_pool", "Recover the concentrated, filtered round-1 preparation",
                StepKind.CLEANUP, ((pooled,InputRole.TEMPLATE),(recovery,InputRole.SELECTION)),
                (concentrated,excluded), changes_molecule=False, source=pool_source)
    graph.discard(excluded, "These fractions leave the selected RT preparation.")
    partition_source = pool_source + "; 10x CG000168 Rev C, Step 2, hardware and consumables only"
    droplets = graph.input("droplet_device", "Chromium Chip E loaded with the local thermoligation mix",
                           MaterialKind.CONDITION, source=partition_source)
    bead = graph.input("bead_oligo", "10x Single Cell ATAC Gel Beads PN 2000132, inlet 2 stock",
                       MaterialKind.ADAPTER, state=tuple(bead_oligo()), source=partition_source)
    oil = graph.input("partition_oil", "Partitioning Oil PN 220088, inlet 3",
                      MaterialKind.CONDITION, source=partition_source)
    partitioned = graph.product("productive_droplets", "Round-1 cDNA carried into bead-barcoding droplets",
                                MaterialKind.MOLECULAR, state=concentrated.state)
    carried_bead = graph.product("carried_droplet_bead_oligo", "Bead barcode contribution in the same droplets",
                                 MaterialKind.ADAPTER, state=bead.state)
    empty = graph.product("unproductive_droplets", "Other droplets with unresolved cell and bead combinations",
                          MaterialKind.MOLECULAR)
    graph.react("partition", "Partition the prepared cell pool and the separate bead stock",
                StepKind.PARTITION,
                ((concentrated,InputRole.TEMPLATE),(bead,InputRole.STRUCTURAL),
                 (oil,InputRole.CONDITION),(droplets,InputRole.CONDITION)),
                (partitioned,carried_bead,empty), source=partition_source)
    graph.mark_terminal(Terminal(empty.id, Disposition.UNRESOLVED,
                                 "Physical fates of other droplets are unassigned."))
    graph.declare_reviewed_scope((rinse.id, recovery.id, "concentrate_rt_pool", oil.id), partition_source)
    bridge=graph.input("bridge","3-prime-ddC bridge oligo",MaterialKind.OLIGO,
                       state=tuple(bridge_oligo()))
    ligase=graph.input("ampligase","thermostable DNA ligase",MaterialKind.CATALYST)
    ligated=graph.product("ligated_first_strand",ligated_first_strand().name,
                          MaterialKind.MOLECULAR,state=ligated_first_strand())
    graph.react("barcode_ligation","Ligate the bead barcode to the RT-primer end",
                StepKind.LIGATION,
                ((partitioned,InputRole.TEMPLATE),(carried_bead,InputRole.STRUCTURAL),
                 (bridge,InputRole.STRUCTURAL),(ligase,InputRole.CATALYST)),(ligated,),
                geometry=AdapterLigationGeometry.known(
                    "splinted",ligation_ready_scene(),ligation_scene(),
                    statement="Published Supplementary Table 1 prints the 3'-ddC bridge and the 5'-phosphorylated RT primers; the gel-bead oligo (P5 + 16-nt round-2 barcode + TCGTCGGCAGCGTC) is drawn only in the published article's Extended Data Fig. 3a, read from the rendered figure."))
    oligos="Datlinger et al. 2021 Supplementary Table 1 (scifi-RNA-seq oligos sheet)"
    tso=graph.input("tso","template-switching oligo",MaterialKind.OLIGO,source=oligos,
                    state=Construct(tso_oligo(),name="scifi-RNA TSO"))
    switch_template = Construct([
        *list(ligated.state)[:-1],
        seg("template-switch register", "X" * 4, placeholder=True, inferred=True),
        seg("copied TSO", revcomp("".join(part.top for part in tso_oligo()[:-1])),
            "tso", inferred=True),
    ], name="Representative switched two-level-barcoded cDNA")
    switched_view = Scene()
    switched_view.strand("switched cDNA", list(switch_template), mod3="OH",
                         label="INFERRED — switched first strand")
    switched=graph.product("switched_cdna","template-switched two-level-barcoded cDNA",
                           MaterialKind.MOLECULAR,state=switched_view,chemical_state=switch_template,inferred=True)
    graph.react("template_switch","INFERRED — copy the distal SMART amplification handle",
                StepKind.TEMPLATE_SWITCHING,
                ((ligated,InputRole.TEMPLATE),(tso,InputRole.STRUCTURAL),
                 (reverse_transcriptase,InputRole.CATALYST)),(switched,))
    preamp_forward=graph.input("preamp_forward","bead-end cDNA enrichment primer (Partial-P5)",
                               MaterialKind.OLIGO,source=oligos,
                               state=Construct([seg("Partial-P5",PARTIAL_P5,"p5")],
                                               name="Partial-P5"))
    preamp_reverse=graph.input("preamp_reverse","TSO-handle cDNA enrichment primer",
                               MaterialKind.OLIGO,source=oligos,
                               state=Construct([seg("TSO_enrichment_primer",rt.SMART_HANDLE,
                                                    "tso")],name="TSO_enrichment_primer"))
    preamp_pol = graph.input("preamp_polymerase", "NEBNext High-Fidelity 2× PCR Master Mix",
                             MaterialKind.CATALYST)
    preamp_dye = graph.input("preamp_dye", "SYBR Green for enrichment monitoring",
                             MaterialKind.CONDITION)
    enrichment_reagents = (
        (preamp_forward, InputRole.STRUCTURAL), (preamp_reverse, InputRole.STRUCTURAL),
        (preamp_pol, InputRole.CATALYST), (preamp_dye, InputRole.CONDITION),
    )
    initial_copy = PrimerExtension(
        switch_template, preamp_reverse.state, len(rt.SMART_HANDLE),
        "The printed TSO enrichment primer first binds the copied TSO on switched cDNA.", template_mod3="OH")
    daughter = initial_copy.product()
    expected_daughter = Construct(complement_segments(list(switch_template)))
    if daughter.top().upper() != expected_daughter.top().upper():
        raise ValueError("The first enrichment copy does not complete the paired template")
    paired_view = Scene.duplex(list(switch_template), label="INFERRED — paired cDNA within enrichment")
    paired = graph.product("paired_enrichment", "paired template within bulk enrichment PCR",
                           MaterialKind.MOLECULAR, state=paired_view,
                           chemical_state=daughter, inferred=True)
    graph.react("first_enrichment_copy", "INFERRED — first complementary copy within bulk enrichment",
                StepKind.EXTENSION, ((switched, InputRole.TEMPLATE), *enrichment_reagents), (paired,), geometry=initial_copy)
    founder = graph.product("enrichment_founder", "paired cDNA presented from the original strand",
                            MaterialKind.MOLECULAR, state=paired.state,
                            chemical_state=switch_template, inferred=True)
    graph.react("identify_enrichment_founder", "Track the paired enrichment template",
                StepKind.GENERIC, ((paired, InputRole.TEMPLATE),), (founder,),
                changes_molecule=False, source=oligos)
    graph.declare_reviewed_scope(("identify_enrichment_founder", founder.id), oligos)
    enrichment_geometry = PCRGeometry.exact(
        founder.chemical_state, PCRPrimer("Partial-P5", PARTIAL_P5, anneal_nt=len(PARTIAL_P5)),
        PCRPrimer("TSO enrichment primer", rt.SMART_HANDLE, anneal_nt=len(rt.SMART_HANDLE)),
        statement="The Table 1 oligos face inward on the paired cDNA made by the first copy.")
    enrichment_product = pcr_product(enrichment_geometry, preamp_forward.state, preamp_reverse.state,
                                     name="Bulk-enriched dual-barcoded cDNA", whole_placeholders=True)
    amplified=graph.product("amplified_cdna","bulk-enriched full cDNA",MaterialKind.MOLECULAR,
                            state=Scene.duplex(list(enrichment_product)),
                            chemical_state=enrichment_product, inferred=True)
    graph.react("preamp","Enrich full template-switched cDNA in bulk",StepKind.PCR,
                ((founder, InputRole.TEMPLATE), *enrichment_reagents),
                (amplified,),geometry=enrichment_geometry)
    tagging_source = source + " (Methods, Tagmentation)"
    loaded_tn5 = graph.input("i7_transposome_stock", "Freshly diluted i7-only transposome",
                             MaterialKind.MOLECULAR, source=tagging_source)
    transposome = graph.product("i7_transposome", "Loaded i7 adapter contribution",
                                MaterialKind.ADAPTER, source=oligos, state=i7_transposome_adapter())
    tn5 = graph.product("tn5", "Tn5 activity in the same transposome stock", MaterialKind.CATALYST)
    graph.react("identify_i7_transposome", "Identify the i7 adapter and Tn5 in the same stock",
                StepKind.GENERIC, ((loaded_tn5, InputRole.TEMPLATE),), (transposome, tn5),
                changes_molecule=False, source=tagging_source)
    tagging_mix = graph.input("tagment_conditions", "Water, Tn5 reaction buffer and dimethylformamide",
                               MaterialKind.CONDITION, source=tagging_source)
    selected = selected_tagmented_strand()
    tagged = graph.product("selected_tagmented", selected.name, MaterialKind.MOLECULAR, state=selected)
    other_tagged = graph.product("tagment_waste", "Tn5/Tn5 and TSO/Tn5 companion fragments",
                                 MaterialKind.MOLECULAR)
    graph.react("tagment", "Tagment enriched cDNA with i7-only Tn5", StepKind.TAGMENTATION,
                ((amplified,InputRole.TEMPLATE), (transposome,InputRole.STRUCTURAL),
                 (tn5,InputRole.CATALYST), (tagging_mix,InputRole.CONDITION)), (tagged,other_tagged),
                source=tagging_source)
    sds = graph.input("tagment_sds", "SDS to inactivate transposase", MaterialKind.CONDITION,
                       source=tagging_source)
    stopped = graph.product("stopped_tagmentation", "Stopped mixture containing both fragment classes",
                             MaterialKind.MOLECULAR, state=tagged.state)
    graph.react("stop_tagmentation", "Inactivate the transposase in the complete tagmentation mixture",
                StepKind.QUENCHING, ((tagged,InputRole.TEMPLATE), (other_tagged,InputRole.TEMPLATE),
                                     (sds,InputRole.CONDITION)), (stopped,), source=tagging_source)
    beads = graph.input("post_tagment_beads", "SPRI beads and EB recovery supplies",
                        MaterialKind.SELECTION, source=tagging_source)
    recovered = graph.product("post_tagment_eluate", "Recovered tagmented cDNA in EB",
                               MaterialKind.MOLECULAR, state=stopped.state)
    rejected = graph.product("post_tagment_discard", "Unretained cleanup material", MaterialKind.WASTE)
    graph.react("recover_tagmented_cdna", "Purify tagmented DNA and collect the EB eluate",
                StepKind.CLEANUP, ((stopped,InputRole.TEMPLATE), (beads,InputRole.SELECTION)),
                (recovered,rejected), changes_molecule=False, source=tagging_source)
    graph.discard(rejected, "Physical cleanup fraction; fragment-class recovery remains unassigned.")
    aliquot = graph.product("library_pcr_aliquot", "15 µL of the recovered tagmented DNA",
                             MaterialKind.MOLECULAR, state=recovered.state)
    reserve = graph.product("post_tagment_reserve", "Remaining tagmented-DNA eluate",
                             MaterialKind.MOLECULAR, state=recovered.state)
    graph.react("allocate_tagmented_cdna", "Allocate the recovered cDNA aliquot for library enrichment",
                StepKind.SPLIT, ((recovered,InputRole.TEMPLATE),), (aliquot,reserve),
                changes_molecule=False, source=tagging_source)
    graph.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED, "Use of remaining eluate is unassigned."))
    graph.declare_reviewed_scope((loaded_tn5.id, "identify_i7_transposome", tagging_mix.id,
                                  sds.id, "stop_tagmentation", beads.id, "recover_tagmented_cdna",
                                  "allocate_tagmented_cdna"), tagging_source)
    partial_p5=graph.input("partial_p5","partial-P5 selective primer",MaterialKind.OLIGO,
                           source=oligos,state=Construct([seg("Partial-P5",PARTIAL_P5,"p5")],
                                                         name="Partial-P5"))
    indexed_p7=graph.input("indexed_p7","indexed P7/s7 primer",MaterialKind.OLIGO,
                           source=oligos,state=indexed_p7_primer())
    enrichment_source = source + " (Methods, Library enrichment)"
    library_pol = graph.input(
        "library_polymerase", "NEBNext High-Fidelity 2× PCR Master Mix M0541S",
        MaterialKind.CATALYST, source=enrichment_source)
    library_dye = graph.input("library_enrichment_dye", "SYBR Green S7563 for enrichment monitoring",
                              MaterialKind.CONDITION, source=enrichment_source)
    final=final_library()
    library=graph.product("library",final.name,MaterialKind.LIBRARY,state=final)
    graph.react("library_pcr","Select bead-end/s7 fragments and add indexed P7",StepKind.PCR,
                ((aliquot,InputRole.TEMPLATE),(partial_p5,InputRole.STRUCTURAL),
                 (indexed_p7,InputRole.STRUCTURAL),(library_pol,InputRole.CATALYST),
                 (library_dye,InputRole.CONDITION)),(library,),
                geometry=PCRGeometry.exact(
                    aliquot.state,PCRPrimer("partial-P5",PARTIAL_P5),
                    PCRPrimer("indexed P7",il.P7+revcomp(P7_INDEX_READ)+nx.S7,
                              anneal_nt=len(nx.S7)),
                    statement="Published Supplementary Table 1 and the Supplementary Protocol library-enrichment step define Partial-P5 and the indexed P7/s7 primers."))
    graph.declare_reviewed_scope((library_pol.id, library_dye.id, "library_pcr"),
                                 enrichment_source)
    finishing_source = source + " (Library enrichment PCR and cleanup)"
    def bead_cleanup(key, label, material, ratio):
        beads = graph.input(key+"_beads", ratio+" AMPure XP", MaterialKind.SELECTION)
        eluate = graph.product(key+"_eluate", label, MaterialKind.LIBRARY, state=material.state)
        waste = graph.product(key+"_waste", "Unretained bead cleanup material", MaterialKind.WASTE)
        graph.react(key, label, StepKind.CLEANUP,
                    ((material, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                    (eluate, waste), changes_molecule=False, source=finishing_source)
        graph.discard(waste, "Excluded during physical cleanup; composition unassigned.")
        return eluate

    clean_well = bead_cleanup("well_spri", "Purify each indexed PCR well", library, "0.7×")
    peers = graph.input("same_p7_peers", "Other purified PCR wells carrying the same P7 index",
                        MaterialKind.LIBRARY)
    pool = graph.product("same_p7_pool", "Pool of wells sharing the P7 index",
                         MaterialKind.LIBRARY, state=final)
    graph.react("pool_same_p7", "Pool purified wells with the same P7 barcode", StepKind.POOL,
                ((clean_well, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)),
                (pool,), changes_molecule=False, source=finishing_source)
    final_pool = bead_cleanup("pool_spri", "Purify the common-P7 pool and elute in EB", pool, "0.8×")
    graph.declare_reviewed_scope(("well_spri_beads", "well_spri", peers.id, "pool_same_p7",
                                  "pool_spri_beads", "pool_spri", final_pool.id), finishing_source)
    lengths={"Read 1":21,"Index 1 (i7)":8,"Index 2 (i5)":16,"Read 2":78}
    qc_source = "Published scifi-RNA-seq Methods, post-PCR library QC and Sequencing sections."
    concentration_sample = graph.product("final_concentration_sample", "Library aliquot for Qubit HS",
                                          MaterialKind.MOLECULAR, state=final_pool.state)
    sizing_sample = graph.product("final_sizing_sample", "Library aliquot for Bioanalyzer High Sensitivity DNA",
                                   MaterialKind.MOLECULAR, state=final_pool.state)
    retained = graph.product("retained_sequencing_pool", "Common-P7 library retained after QC sampling",
                             MaterialKind.LIBRARY, state=final_pool.state)
    graph.react("allocate_final_qc", "Sample the final pool for concentration and sizing",
                StepKind.SPLIT, ((final_pool, InputRole.TEMPLATE),), (concentration_sample, sizing_sample, retained),
                changes_molecule=False, source=qc_source)
    for key, sample, method, label in (
        ("qubit", concentration_sample, "Qubit HS DNA assay", "Library concentration"),
        ("bioanalyzer", sizing_sample, "Bioanalyzer High Sensitivity DNA chip, 1.5 ng library",
         "Library size profile"),
    ):
        assay = graph.input("final_" + key, method, MaterialKind.CONDITION, source=qc_source)
        result = graph.product(key + "_assay_result", label, MaterialKind.QC)
        measure = "measure_" + key
        graph.react(measure, "Measure " + label.lower(), StepKind.GENERIC,
                    ((sample, InputRole.ANALYTE), (assay, InputRole.CONDITION)), (result,),
                    changes_molecule=False, source=qc_source)
        graph.mark_terminal(Terminal(result.id, Disposition.QC, "Separate analytical material."))
        graph.declare_reviewed_scope((assay.id, measure), qc_source)
    dilution = graph.input("novaseq_dilution", "Published EB/Tween-20 dilution for NovaSeq 6000",
                           MaterialKind.CONDITION, source=qc_source)
    loaded = graph.product("novaseq_pool", "Diluted scifi-RNA-seq pool presented for acquisition",
                           MaterialKind.LIBRARY, state=retained.state)
    graph.react("prepare_novaseq_pool", "Prepare the retained pool for NovaSeq acquisition",
                StepKind.GENERIC, ((retained, InputRole.TEMPLATE), (dilution, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=qc_source)
    graph.declare_reviewed_scope(("allocate_final_qc", "novaseq_dilution", "prepare_novaseq_pool",
                                  "novaseq_pool"), qc_source)
    instrument = graph.input("novaseq_6000", "Illumina NovaSeq 6000 with standard sequencing primers",
                             MaterialKind.CONDITION, source=qc_source)
    submitted = graph.product("submitted_novaseq_pool", "Diluted pool submitted for sequencing",
                              MaterialKind.LIBRARY, state=loaded.state)
    graph.react("submit_novaseq_pool", "Submit the prepared pool to the NovaSeq 6000",
                StepKind.GENERIC, ((loaded, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (submitted,), changes_molecule=False, source=qc_source)
    graph.declare_reviewed_scope((instrument.id, "submit_novaseq_pool", submitted.id), qc_source)
    graph.sequence(submitted,SequencingPlan(
        library=submitted.state,primers=SEQ_PRIMERS,acquired_roles=tuple(lengths),read_lengths=lengths,
        limitation="Index 1 is used for sample demultiplexing when experiments are pooled. Read 2 cycles precede optional poly(A) trimming during alignment.",
        read_uses={"Read 1":"extract","Index 1 (i7)":"demultiplex",
                   "Index 2 (i5)":"extract","Read 2":"include"}))
    graph.declare_reviewed_scope((
        "fixed_cells","rt_primer","reverse_transcriptase","reverse_transcribe","peer_wells",
        "pool","droplet_device","partition","bead_oligo","bridge","ampligase",
        "barcode_ligation","tso","template_switch","preamp_forward","preamp_reverse",
        "preamp_polymerase","preamp_dye","first_enrichment_copy","preamp","i7_transposome","tn5","tagment","partial_p5",
        "indexed_p7","library"),source)
    graph.annotate(SourceDiscrepancy(
        target="library_pcr", title="P7 index orientation differs within the published oligo table",
        claims=(
            SourceClaim("Datlinger et al. 2021 Supplementary Table 1 (oligos sheet), P7-001–P7-008",
                        "The primer contains the reverse complement of the listed P7_index_seq; P7-001 has TCGCCTTA for listed TAAGGCGA."),
            SourceClaim("The same table, P7-009–P7-016",
                        "The primer contains the listed bases as written; P7-009 has AAGAGGCA for listed N711 AAGAGGCA.")),
        model_choice="The representative library uses P7-001 and its printed primer sequence; it does not silently normalize P7-009–P7-016.",
        evidence="Direct comparison of each printed full primer and its index column shows the orientation change.",
        uncertainty="It is unknown whether the last eight primers were synthesized as printed or transcribed incorrectly.",
        slot=AnnotationSlot.INTRO))
    graph.annotate(SourceDiscrepancy(
        target="barcode_ligation", title="Thermoligation denaturation temperature",
        claims=(
            SourceClaim("Datlinger et al. 2021 Supplementary Protocol v2021-01-25, thermoligation (scATAC v1.0 and v1.1 chips)",
                        "Twelve cycles of 95 °C for 30 s and 59 °C for 2 min."),
            SourceClaim("Datlinger et al. 2021 Methods, 'Microfluidic thermoligation barcoding'",
                        "Twelve cycles of 98 °C for 30 s and 59 °C for 2 min.")),
        model_choice="The graph records thermoligation without fixing a temperature; the note presents both recipes.",
        evidence="Both parts of the published article describe the same round-2 bead barcode ligation with different denaturation settings.",
        uncertainty="Whether this was a deliberate protocol revision is not established.",
        slot=AnnotationSlot.INTRO))
    return graph.require_publishable()
