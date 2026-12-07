"""Molecular construct model for HyDrop-RNA (De Rop et al., 2022)."""
from __future__ import annotations

import illumina as il
import rt
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from adapter_ligation import reported_adapter_end
from assembly_geometry import pcr_product
from endprep import dA_tailed_scene, ligation_product_scene, repair_and_dA_tail
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (DetailView, Disposition, Terminal, InputRole,MaterialKind,ProtocolGraph,SequencingPlan,StepKind)

UMI_FEATURE = feature("umi", "umi", "random")
I5_FEATURE = feature("sample_index_i5", "sample_index", "fixed")
I7_FEATURE = feature("sample_index_i7", "sample_index", "fixed")


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    if name == "UMI": kw.setdefault("feature", UMI_FEATURE)
    elif name in ("i5", "i5 sample index"): kw.setdefault("feature", I5_FEATURE)
    elif name in ("i7", "i7 reverse complement"): kw.setdefault("feature", I7_FEATURE)
    return Segment(name=name, top=top, tag=tag, **kw)


T7_PROMOTER = "TAATACGACTCACTATAGGG"
ACRYDITE_PRIMER = "T" * 7 + T7_PROMOTER + rt.SMART_HANDLE + "AC"
LINK1 = "CAGCTACTGC"
LINK2 = "CGAGTACCCT"
TSO = rt.SMART_HANDLE + "GAAT" + "GGG"
TSO_P = rt.SMART_HANDLE
I7_OLIGO_INDEX = "CGCTCAGTTC"
I5_OLIGO_INDEX = "TCGTGGAGCG"
HYI7_SPACER = "CTGTCCGCGG"
HYI7_SITE = HYI7_SPACER + rt.SMART_HANDLE + "AC"
CUSTOM_INDEX1 = revcomp(HYI7_SITE)
CUSTOM_READ2 = HYI7_SITE
# HYi5_TruSeq carries only the 5' 23 nt of the TruSeq Read 1 arm (Supplementary file 4).
HYI5_READ1_ARM = il.TRUSEQ_READ1[:23]


def barcode(name: str) -> Segment:
    part = name.replace("barcode ", "round ")
    return seg(name, "B" * 10, "cbc", placeholder=True,
               feature=feature(name.replace(" ", "_"), "cell_barcode", "combinatorial",
                               group="cell_barcode", part=part))


def bead_oligo() -> Construct:
    """Final RNA bead oligo; linkage and barcode order are fixed by construction."""
    return Construct([
        seg("poly(T) before promoter", "T" * 7),
        seg("T7 promoter", T7_PROMOTER),
        seg("SMART handle", rt.SMART_HANDLE, "tso"),
        seg("AC", "AC"),
        barcode("barcode 1"), seg("linker 1", LINK1),
        barcode("barcode 2"), seg("linker 2", LINK2),
        barcode("barcode 3"),
        seg("UMI", "N" * 8, "umi", placeholder=True),
        seg("poly(T)", "T" * 30),
    ], name="HyDrop-RNA bead oligo")


def tso_oligo() -> list[Segment]:
    return [seg("SMART handle", rt.SMART_HANDLE, "tso"), seg("GAAT", "GAAT"),
            seg("rGrGrG", "rGrGrG", placeholder=True)]


def hyi7_primer() -> list[Segment]:
    return [seg("P7", il.P7, "p7"), seg("i7", I7_OLIGO_INDEX, "cbc"),
            seg("spacer", HYI7_SPACER), seg("SMART handle + AC", rt.SMART_HANDLE + "AC", "tso")]


def hyi5_primer() -> list[Segment]:
    """HYi5_TruSeq as ordered: the Read 1 arm stops 10 nt short of `CTTCCGATCT`.

    Supplementary file 4 (sheet "Protocol_primers", rows HYi5_TruSeq_1..5) prints
    `P5 + i5 + ACACTCTTTCCCTACACGACGCT`, i.e. the first 23 nt of the TruSeq Read 1
    arm. The full arm is already present in the library, installed by the NEBNext
    hairpin adapter; the primer only needs the 3' part of it to anneal.
    """
    return [seg("P5", il.P5, "p5"), seg("i5", I5_OLIGO_INDEX, "cbc"),
            seg("TruSeq Read 1, 5' 23 nt as ordered", HYI5_READ1_ARM, "r1")]


def rt_scene(insert_nt: int = 28) -> Scene:
    """Released bead primer annealed to a poly(A)-tailed transcript."""
    primer = list(bead_oligo())
    mrna = [seg("transcript", "X" * insert_nt, placeholder=True),
            seg("poly(A)", "A" * 30)]
    sc = Scene()
    sc.strand("mRNA", mrna, label="mRNA", mod3="poly(A)")
    sc.anneal("bead primer", primer, to="mRNA", pair=("poly(T)", "poly(A)"),
              label="released bead primer")
    sc.arrow("bead primer", "reverse transcription and template switching")
    return sc


def switched_first_strand(insert_nt: int = 28) -> Construct:
    return Construct([
        *first_strand(insert_nt),
        seg("copied TSO suffix", revcomp("GAAT")),
        seg("opposite SMART handle", revcomp(TSO_P), "tso"),
    ], name="HyDrop-RNA switched single-strand cDNA")


def amplified_cdna(insert_nt: int = 28) -> Construct:
    """The paired TSO-P boundaries exclude the upstream T7 prefix."""
    return switched_first_strand(insert_nt).slice(
        "SMART handle", "opposite SMART handle", name="HyDrop-RNA amplified cDNA")


def final_library(insert_nt: int = 28) -> Construct:
    """P5-to-P7' bead-end library selected by HYi5/HYi7 PCR."""
    lib = Construct([
        seg("P5", il.P5, "p5"), seg("i5 sample index", I5_OLIGO_INDEX, "cbc"),
        seg("TruSeq Read 1", il.TRUSEQ_READ1, "r1"),
        seg("cDNA", "X" * insert_nt, placeholder=True), seg("poly(A)", "A" * 30),
        seg("UMI", "N" * 8, "umi", placeholder=True), barcode("barcode 3"),
        seg("linker 2, plate orientation", revcomp(LINK2)), barcode("barcode 2"),
        seg("linker 1, plate orientation", revcomp(LINK1)), barcode("barcode 1"),
        seg("HYi7 site reverse complement", revcomp(HYI7_SITE), "tso"),
        seg("i7 reverse complement", revcomp(I7_OLIGO_INDEX), "cbc"),
        seg("P7 reverse complement", il.P7_RC, "p7"),
    ], name="HyDrop-RNA sequencing library")
    problems = sp.verify(lib, SEQ_PRIMERS)
    if problems:
        raise ValueError("invalid final HyDrop-RNA construct: " + "; ".join(problems))
    return lib


SEQ_PRIMERS = (
    sp.TRUSEQ["R1"],
    sp.custom("Index 1 (i7)", "HyDrop custom Index 1", CUSTOM_INDEX1,
              "De Rop et al. 2022, Supplementary file 3"),
    sp.TRUSEQ["I2"],
    sp.custom("Read 2", "HyDrop custom Read 2", CUSTOM_READ2,
              "De Rop et al. 2022, Supplementary file 3"),
)


def final_scene() -> Scene:
    return Scene.duplex(list(final_library()), label="library")


def read2_layout() -> list[tuple[str, str]]:
    spans=sp.feature_spans(final_library(),SEQ_PRIMERS,{"Read 2":58})
    by_start={x.cycle_start:(x.cycles,x.feature.label+(
              f" ({x.feature.part})" if x.feature.part else "")) for x in spans}
    return [by_start[1],("11–20","linker 1"),by_start[21],
            ("31–40","linker 2"),by_start[41],by_start[51]]


def first_strand(insert_nt: int = 28) -> Construct:
    return Construct([*bead_oligo(),seg("cDNA","X"*insert_nt,placeholder=True),
                      seg("untemplated C","CCC")],name="HyDrop-RNA first-strand cDNA")


def protocol_graph() -> ProtocolGraph:
    source="Defining source: https://doi.org/10.7554/eLife.73971"
    graph=ProtocolGraph("HyDrop-RNA",authority=source)
    precursor=graph.input("bead_precursor","acrydite hydrogel bead primer",
                          MaterialKind.ADAPTER)
    barcode_plates=graph.input("barcode_plates","three 96-way barcode extension plates",
                               MaterialKind.OLIGO)
    bead_pol=graph.input("bead_polymerase","bead-extension polymerase",MaterialKind.CATALYST)
    bead=graph.product("barcoded_bead",bead_oligo().name,MaterialKind.ADAPTER,state=bead_oligo())
    graph.react("bead_synthesis","Build the three-round split-pool-barcoded RNA bead oligo",
                StepKind.EXTENSION,
                ((precursor,InputRole.TEMPLATE),(barcode_plates,InputRole.STRUCTURAL),
                 (bead_pol,InputRole.CATALYST)),(bead,))
    cells=graph.input("cells","single-cell suspension",MaterialKind.BIOLOGICAL,primary=True)
    droplets=graph.input("droplet_device","HyDrop droplet generator",MaterialKind.CONDITION)
    productive=graph.product("productive_droplets","droplets containing cell and barcoded bead",
                              MaterialKind.MOLECULAR)
    empty=graph.product("unproductive_droplets","droplets without a usable cell/bead pair",
                        MaterialKind.WASTE)
    graph.react("partition","Co-encapsulate cells with barcoded hydrogel beads",
                StepKind.PARTITION,
                ((cells,InputRole.TEMPLATE),(bead,InputRole.STRUCTURAL),
                 (droplets,InputRole.CONDITION)),(productive,empty))
    graph.discard(empty,"unproductive droplets do not contribute indexed library molecules")
    dtt=graph.input("dtt","DTT hydrogel-solubilization condition",MaterialKind.CONDITION)
    released=graph.product("released_capture","released bead primers with cellular RNA",
                           MaterialKind.MOLECULAR,state=rt_scene())
    matrix=graph.product("bead_matrix","insoluble hydrogel bead remnants",MaterialKind.WASTE)
    graph.react("release_bead","Dissolve the hydrogel bead and release capture primers",
                StepKind.SOLUBILIZATION,
                ((productive,InputRole.TEMPLATE),(dtt,InputRole.CONDITION)),(released,matrix))
    graph.discard(matrix,"the hydrogel matrix is not part of the library")
    reverse_transcriptase=graph.input("reverse_transcriptase","reverse transcriptase",
                                     MaterialKind.CATALYST)
    first=graph.product("first_strand",first_strand().name,MaterialKind.MOLECULAR,
                        state=first_strand())
    graph.react("reverse_transcribe","Reverse-transcribe poly(A) RNA from released bead primers",
                StepKind.REVERSE_TRANSCRIPTION,
                ((released,InputRole.TEMPLATE),(bead,InputRole.STRUCTURAL),
                 (reverse_transcriptase,InputRole.CATALYST)),(first,))
    tso=graph.input("tso","template-switching oligo",MaterialKind.OLIGO,
                    state=tuple(tso_oligo()))
    switched_reference = switched_first_strand()
    switched=graph.product("switched_cdna","template-switched HyDrop single-strand cDNA",
                           MaterialKind.MOLECULAR,state=switched_reference)
    graph.react("template_switch","Install the distal SMART handle",
                StepKind.TEMPLATE_SWITCHING,
                ((first,InputRole.TEMPLATE),(tso,InputRole.STRUCTURAL),
                 (reverse_transcriptase,InputRole.CATALYST)),(switched,))
    exonuclease=graph.input("exonuclease","Exonuclease I",MaterialKind.CATALYST)
    cleaned=graph.product("cleaned_cdna","template-switched cDNA after primer cleanup",
                          MaterialKind.MOLECULAR,state=switched_reference)
    oligo_waste=graph.product("oligo_waste","digested unused bead primers",MaterialKind.MOLECULAR)
    graph.react("cleanup","Digest unused bead primers",StepKind.DIGESTION,
                ((switched,InputRole.TEMPLATE),(exonuclease,InputRole.CATALYST)),
                (cleaned,oligo_waste))
    graph.mark_terminal(Terminal(oligo_waste.id,Disposition.UNRESOLVED,"Exonuclease digestion creates fragments; subsequent physical recovery is not separately represented."))
    tso_primer = Construct([seg("TSO-P", TSO_P, "tso")], name="TSO-P")
    tso_p=graph.input("tso_p","TSO-P cDNA-PCR primer",MaterialKind.OLIGO,state=tso_primer)
    preamp_pol=graph.input("preamp_polymerase","cDNA PCR polymerase",MaterialKind.CATALYST)
    opening = PrimerExtension(
        switched_reference, tso_primer, len(TSO_P),
        "The printed TSO-P primes at the copied distal SMART site on single-stranded cDNA. "
        "The original capture strand still carries its upstream T7 prefix.")
    copied_reference = opening.product("first TSO-P extension")
    paired_scene = Scene()
    paired_scene.strand("switched first strand", list(switched_reference),
                        label="switched cDNA with its capture-primer prefix")
    paired_scene.anneal("TSO-P copy", list(copied_reference), to="switched first strand",
                        pair=("TSO-P", "opposite SMART handle"), label="first TSO-P copy")
    paired = graph.product("paired_cdna","paired cDNA after first TSO-P extension",
                           MaterialKind.MOLECULAR,state=paired_scene,chemical_state=copied_reference)
    graph.react("preamp_first_copy","Extend TSO-P on the switched single strand within the cDNA PCR",
                StepKind.EXTENSION,
                ((cleaned,InputRole.TEMPLATE),(tso_p,InputRole.STRUCTURAL),
                 (preamp_pol,InputRole.CATALYST)),(paired,),geometry=opening)
    geometry = PCRGeometry.symmetric(
        paired.chemical_state, PCRPrimer("TSO-P", TSO_P, len(TSO_P)),
        statement="The same primer binds both inward-facing SMART contacts in the duplex "
                  "formed by the first extension. The bounded amplicon excludes the upstream T7 prefix.")
    copy_oriented = pcr_product(geometry, tso_p.state, tso_p.state,
                                name="Amplicon on the TSO-P copy orientation", whole_placeholders=True)
    expected = amplified_cdna()
    bead_oriented = Construct(complement_segments(copy_oriented.segments), name=expected.name)
    if not PrimerExtension.matches_reference(bead_oriented, expected):
        raise ValueError("The derived TSO-P amplicon must retain the bead barcodes and UMI")
    amplified=graph.product("amplified_cdna",expected.name,MaterialKind.MOLECULAR,
                            state=expected, chemical_state=bead_oriented)
    graph.react("preamp","Amplify between SMART handles within the 13-cycle TSO-P program",StepKind.PCR,
                ((paired,InputRole.TEMPLATE),(tso_p,InputRole.STRUCTURAL),
                 (preamp_pol,InputRole.CATALYST)),(amplified,), geometry=geometry)
    endprep = graph.input("endprep_mix", "NEBNext Ultra II FS Enzyme Mix and Reaction Buffer",
                          MaterialKind.CATALYST)
    prepared_model = repair_and_dA_tail(Construct([
        seg("HyDrop cDNA fragment", "X" * 36, placeholder=True)], name="HyDrop cDNA fragment"))
    prepared = graph.product("prepared_fragments", "End-prepared DNA in the fragmentation reaction",
                             MaterialKind.MOLECULAR,
                             state=dA_tailed_scene(prepared_model, label="End-prepared HyDrop cDNA"))
    graph.react("end_prepare", "Fragment, end-repair and dA-tail cDNA with one Ultra II FS mixture",
                StepKind.FRAGMENTATION, ((amplified, InputRole.TEMPLATE), (endprep, InputRole.CATALYST)),
                (prepared,))
    prep_beads = graph.input("end_prep_beads", "0.8× AMPure after fragmentation and end preparation",
                             MaterialKind.SELECTION)
    eluate = graph.product("prepared_eluate", "35 µL end-prepared cDNA eluate",
                           MaterialKind.MOLECULAR, state=prepared.state)
    prep_waste = graph.product("end_prep_waste", "Excluded bead cleanup fractions",
                               MaterialKind.WASTE)
    graph.react("end_prep_cleanup", "Purify end-prepared cDNA before adapter ligation", StepKind.CLEANUP,
                ((prepared, InputRole.TEMPLATE), (prep_beads, InputRole.SELECTION)),
                (eluate, prep_waste), changes_molecule=False)
    graph.discard(prep_waste, "Excluded physical fractions; composition and recovery unassigned.")
    adapter=graph.input("nebnext_hairpin","NEBNext hairpin adapter",MaterialKind.ADAPTER)
    ligase=graph.input("ligase","DNA ligase",MaterialKind.CATALYST)
    body = seg("Fragmented cDNA interval", "X" * 36, placeholder=True)
    tail = seg("cDNA-derived dA", "A", inferred=True)
    junction = ligation_product_scene(
        Construct((seg("Opposing adapter window", "X" * 12, placeholder=True),
                   seg("Opposed adapter dT", "T", inferred=True), body, tail,
                   seg("Hairpin proximal arm", "X" * 12, placeholder=True))),
        body.name, tail.name, label="INFERRED — guide-compatible local ligation interval",
    )
    ligated=graph.product("hairpin_ligated","NEBNext-hairpin-ligated HyDrop fragments",
                          MaterialKind.MOLECULAR, state=junction, inferred=True)
    graph.react("adapter_ligation","Ligate the NEBNext hairpin adapter",StepKind.LIGATION,
                ((eluate,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),
                 (ligase,InputRole.CATALYST)),(ligated,),
                geometry=reported_adapter_end(
                    "NEBNext hairpin",kind="cohesive",polarity="3-prime",
                    terminal_sequence="T", substrate_scenes=(eluate.state,),
                    statement="The NEBNext hairpin presents a terminal 3′ T to the retained dA-tailed cDNA eluate. Exact ligated junctions remain unassigned."))
    recovery_source = "Published HyDrop-RNA Methods, PMC8993220, HyDrop-RNA single-cell library preparation."
    recovery_mix = graph.input("post_ligation_beads", "EB and 0.8× AMPure after adapter ligation",
                               MaterialKind.SELECTION, source=recovery_source)
    recovered = graph.product("post_ligation_eluate", "30 µL recovered adapter-ligated DNA",
                              MaterialKind.MOLECULAR, state=ligated.state)
    excluded_ligation = graph.product("post_ligation_waste", "Excluded supernatant and wash fractions",
                                      MaterialKind.WASTE)
    graph.react("post_ligation_cleanup", "Recover the ligation product before indexing PCR",
                StepKind.CLEANUP, ((ligated, InputRole.TEMPLATE), (recovery_mix, InputRole.SELECTION)),
                (recovered, excluded_ligation), changes_molecule=False, source=recovery_source)
    graph.discard(excluded_ligation, "Excluded by the published post-ligation bead workup.")
    graph.declare_reviewed_scope(("post_ligation_beads", "post_ligation_cleanup"), recovery_source)
    hyi5=graph.input("hyi5","HYi5 TruSeq library-PCR primer",MaterialKind.OLIGO,
                     state=tuple(hyi5_primer()))
    hyi7=graph.input("hyi7","HYi7 bead-end library-PCR primer",MaterialKind.OLIGO,
                     state=tuple(hyi7_primer()))
    library_pol = graph.input("library_polymerase", "50 µL 2× KAPA HiFi PCR master mix",
                              MaterialKind.CATALYST, source=recovery_source)
    assembled = graph.product("library_pcr_mix", "Whole 30 µL ligated DNA eluate with both index primers",
                              MaterialKind.MOLECULAR, state=recovered.state)
    graph.react("assemble_library_pcr", "Combine the ligated eluate with Hy-i5, Hy-i7 and KAPA HiFi",
                StepKind.GENERIC, ((recovered, InputRole.TEMPLATE), (hyi5, InputRole.STRUCTURAL),
                                   (hyi7, InputRole.STRUCTURAL), (library_pol, InputRole.CATALYST)),
                (assembled,), changes_molecule=False, source=recovery_source)
    graph.declare_reviewed_scope(("library_polymerase", "assemble_library_pcr"), recovery_source)
    final=final_library()
    amplified=graph.product("amplified_library", "Indexed library before final bead recovery",
                            MaterialKind.MOLECULAR, state=final)
    graph.react("library_pcr","Select bead-end fragments and add indexed P5/P7 arms",
                StepKind.PCR,
                ((assembled,InputRole.TEMPLATE),(hyi5,InputRole.STRUCTURAL),
                 (hyi7,InputRole.STRUCTURAL),(library_pol,InputRole.CATALYST)),(amplified,),
                geometry=PCRGeometry.unavailable(
                    assembled.state,
                    reason="The published route takes the entire bead-purified ligation eluate into PCR. "
                           "The article gives no hairpin-opening operation between ligation and "
                           "bead recovery. The later protocols.io v5 specifies USER at that "
                           "boundary. Its applicability to the original preparation and the "
                           "occupied sites remain unassigned."))
    opened_reference = Construct((
        seg("Adjacent copyable cDNA", "X" * 24, placeholder=True),
        seg("Complement of the guide opened Read 1 arm", revcomp(il.NEBNEXT_ARM_READ1), inferred=True),
    ), name="Conditional complementary strand of an opened NEBNext adapter")
    reference_contact = PrimerExtension(
        opened_reference, Construct(hyi5_primer()), len(HYI5_READ1_ARM),
        "The printed HYi5 3′ arm can prime the copied complement of the opened NEBNext Read 1 arm.",
    )
    graph.annotate(DetailView(
        "library_pcr", "INFERRED — HYi5 reference after opening and first adapter copy",
        reference_contact.statement + " This comparison requires both opening and copying. "
        "De Rop et al. protocols.io v5 (10.17504/protocols.io.dm6gpwqjjlzp/v5, "
        "steps 7.3–7.4) explicitly adds USER after ligation and before bead recovery. "
        "The original paper points to b4xwqxpe and does not specify that operation in "
        "its Methods. The original preparation's opening and both founding contacts "
        "remain unresolved.",
        state=reference_contact,
    ))
    beads = graph.input("final_ampure_beads", "0.8× AMPure beads", MaterialKind.SELECTION)
    library = graph.product("library", final.name, MaterialKind.LIBRARY, state=final)
    excluded = graph.product("final_ampure_excluded", "Final bead cleanup supernatant and washes",
                             MaterialKind.WASTE)
    graph.react("final_ampure", "Purify the amplified library and elute in 30 µL EB",
                StepKind.CLEANUP, ((amplified, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (library, excluded), changes_molecule=False)
    graph.discard(excluded, "Excluded before sequencing")
    lengths={"Read 1":50,"Index 1 (i7)":10,"Index 2 (i5)":10,"Read 2":58}
    acquisition_source = "Published De Rop et al. PMC8993220 Methods, Sequencing; Supplementary file 3"
    platform = graph.input("nextseq_2000", "Illumina NextSeq 2000", MaterialKind.CONDITION,
                           source=acquisition_source)
    index_primer = graph.input("custom_i7_read_primer", "Published custom Index 1 primer",
                               MaterialKind.OLIGO,
                               state=Construct([Segment("HyDrop custom Index 1", CUSTOM_INDEX1)]),
                               source=acquisition_source)
    barcode_primer = graph.input("custom_r2_read_primer", "Published custom Read 2 primer",
                                 MaterialKind.OLIGO,
                                 state=Construct([Segment("HyDrop custom Read 2", CUSTOM_READ2)]),
                                 source=acquisition_source)
    loaded = graph.product("loaded_library", "Recovered HyDrop library submitted with custom primers",
                           MaterialKind.LIBRARY, state=library.state)
    graph.react("submit_library", "Submit the bead-recovered library for NextSeq 2000 acquisition",
                StepKind.GENERIC,
                ((library, InputRole.TEMPLATE), (platform, InputRole.CONDITION),
                 (index_primer, InputRole.STRUCTURAL), (barcode_primer, InputRole.STRUCTURAL)),
                (loaded,), changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope((platform.id, index_primer.id, barcode_primer.id,
                                  "submit_library", loaded.id), acquisition_source)
    graph.sequence(loaded,SequencingPlan(
        library=final,primers=SEQ_PRIMERS,acquired_roles=tuple(lengths),read_lengths=lengths,
        read_uses={"Read 1":"include","Index 1 (i7)":"demultiplex",
                   "Index 2 (i5)":"demultiplex","Read 2":"extract"}))
    graph.declare_reviewed_scope((
        "bead_precursor","barcode_plates","bead_polymerase","bead_synthesis","cells",
        "droplet_device","partition","dtt","release_bead","reverse_transcriptase",
        "reverse_transcribe","tso","template_switch","exonuclease","cleanup","tso_p",
        "preamp_polymerase","preamp_first_copy","preamp","endprep_mix","end_prepare",
        "end_prep_beads","end_prep_cleanup",
        "nebnext_hairpin","ligase","adapter_ligation","hyi5",
        "hyi7","library_pcr","final_ampure_beads","final_ampure","library"),source)
    return graph.require_publishable()
