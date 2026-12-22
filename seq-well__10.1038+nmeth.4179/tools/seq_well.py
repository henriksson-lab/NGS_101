"""Molecular construct model for Seq-Well (Gierahn et al., 2017)."""
from __future__ import annotations

import illumina as il
import nextera as nx
import rt
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal)

CELL_BARCODE = feature("cell_barcode", "cell_barcode", "random")
UMI_FEATURE = feature("umi", "umi", "random")
I7_FEATURE = feature("sample_index_i7", "sample_index", "unknown")
FEATURES = {"cell barcode": CELL_BARCODE, "UMI": UMI_FEATURE,
            "i7 reverse complement": I7_FEATURE}


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    kw.setdefault("feature", FEATURES.get(name))
    return Segment(name=name, top=top, tag=tag, **kw)


LINKER = "T" * 7
SPACER = "GCCTGTCCGCGG"
BEAD_TEMPLATE = LINKER + rt.SMART_HANDLE + "AC" + "J" * 12 + "N" * 8 + "T" * 30
TSO = rt.SMART_HANDLE + "GAAT" + "GGG"
SMART_PCR = rt.SMART_HANDLE
P5_HYBRID = il.P5 + SPACER + rt.SMART_HANDLE + "AC"
CUSTOM_R1 = SPACER + rt.SMART_HANDLE + "AC"


def bead_primer() -> list[Segment]:
    return [seg("bead linker", LINKER), seg("SMART handle", rt.SMART_HANDLE, "tso"),
            seg("AC", "AC"), seg("cell barcode", "N" * 12, "cbc", placeholder=True),
            seg("UMI", "N" * 8, "umi", placeholder=True), seg("dT30", "T" * 30)]


def tso() -> list[Segment]:
    return [seg("SMART handle", rt.SMART_HANDLE, "tso"), seg("GAAT", "GAAT"),
            seg("rGrGrG", "GGG", "tso")]


def p5_hybrid() -> list[Segment]:
    return [seg("P5", il.P5, "p5"), seg("spacer", SPACER, "r1"),
            seg("SMART handle", rt.SMART_HANDLE, "tso"), seg("AC", "AC")]


def capture_scene() -> Scene:
    mrna=[seg("RNA body","X"*28,placeholder=True),seg("poly(A)","A"*30)]
    sc=Scene(); sc.strand("mRNA",mrna,label="captured mRNA")
    sc.anneal("bead primer",bead_primer(),to="mRNA",pair=("dT30","poly(A)"),label="bead primer",mod5="bead")
    sc.arrow("bead primer","reverse transcriptase"); return sc


def first_strand() -> Construct:
    return Construct([*bead_primer(),seg("antisense cDNA","X"*28,placeholder=True),
                      seg("representative untemplated C","CCC","tso",inferred=True)],name="Seq-Well first-strand cDNA")


def template_switch_scene() -> Scene:
    first=first_strand(); sc=Scene(); sc.strand("first strand",list(first),label="first strand",mod5="bead")
    sc.anneal("TSO",tso(),to="first strand",pair=("rGrGrG","representative untemplated C"),label="TSO",above=True)
    sc.arrow("first strand","RT switches template"); return sc


def wta_product() -> Construct:
    return Construct([*first_strand(),seg("copied GAAT",revcomp("GAAT"),inferred=True),
                      seg("copied SMART handle",revcomp(rt.SMART_HANDLE),"tso",inferred=True)],
                     name="Seq-Well template-switched cDNA")


def switched_view(construct, *, bead=False):
    sc = Scene()
    sc.strand("tracked strand", list(construct), label=construct.name,
              mod5="bead" if bead else "")
    return sc


def prepare_wta_duplex(graph, template, primer, polymerase):
    """Trace productive SMART copies from the native bead-tethered precursor."""
    first = PrimerExtension(template.chemical_state, primer.chemical_state, len(SMART_PCR),
                            statement="SMART primer anneals on the copy of the TSO handle.")
    opposite = first.product("first SMART copy extending toward the bead")
    second = PrimerExtension(opposite, primer.chemical_state, len(SMART_PCR),
                             statement="The SMART primer can land on the newly copied bead handle.")
    top = second.product("SMART-primed strand with both WTA sites")
    duplex = Scene()
    duplex.strand("amplifiable strand", list(top), label="representative second WTA copy")
    duplex.anneal("founding opposite", list(opposite), to="amplifiable strand",
                  pair=("5′ / SMART handle'", top.segments[0].name),
                  label="first WTA copy; copied bead spacer may overhang")
    copies = (
        ("smart_first", first, opposite, switched_view(opposite), "SMART copies the bead-bound strand"),
        ("smart_second", second, top, duplex, "SMART copies the opposite strand"),
    )
    for key, geometry, material, state, caption in copies:
        result = graph.product(key + "_product", material.name, MaterialKind.MOLECULAR,
                               chemical_state=material, state=state, inferred=True)
        graph.react(key, "INFERRED within WTA — " + caption, StepKind.EXTENSION,
                    ((template, InputRole.TEMPLATE),(primer, InputRole.STRUCTURAL),
                     (polymerase, InputRole.CATALYST)),(result,),geometry=geometry)
        template = result
    return template, top


def selected_tagmented_strand(insert_nt: int=34) -> Construct:
    return Construct([
        seg("SMART handle",rt.SMART_HANDLE,"tso"),seg("AC","AC"),
        seg("cell barcode","B"*12,"cbc",placeholder=True),seg("UMI","U"*8,"umi",placeholder=True),
        seg("poly(T)","T"*30),seg("antisense cDNA","X"*insert_nt,placeholder=True),
        seg("mosaic end reverse complement",nx.ME_RC,"me"),seg("s7 reverse complement",nx.S7_RC,"s7")],
        name="Seq-Well bead-end tagmented strand")


READ1=sp.custom("Read 1","Seq-Well custom Read 1",CUSTOM_R1,
                "Gierahn et al. 2017, Supplementary Table 1")
SEQ_PRIMERS=(READ1,sp.NEXTERA["I1"],sp.NEXTERA["R2"])


def final_library(insert_nt: int=34) -> Construct:
    selected=selected_tagmented_strand(insert_nt)
    lib=Construct([seg("P5",il.P5,"p5"),seg("spacer",SPACER,"r1"),*list(selected),
                   seg("i7 reverse complement","I"*8,"cbc",placeholder=True),
                   seg("P7 reverse complement",il.P7_RC,"p7")],name="Seq-Well sequencing library")
    for p in SEQ_PRIMERS:
        if sp.locate(lib,p) is None: raise ValueError(f"{p.name} does not land on {lib.name}")
    return lib


def primer_landings(lib: Construct|None=None):
    lib=lib or final_library(); out=[]
    for p in SEQ_PRIMERS:
        h=sp.locate(lib,p)
        if h is None: raise ValueError(f"{p.name} does not land on {lib.name}")
        out.append((p,h))
    return out


def read1_layout(lib: Construct | None = None) -> list[tuple[str, str]]:
    return [(x.cycles, x.feature.label) for x in
            sp.feature_spans(lib or final_library(), SEQ_PRIMERS, {"Read 1": 20})]


MASTER = "Seq-Well Master Protocol V1.0 (2/13/2017), Nature Methods MOESM238"


def _cleanup(graph, reviewed, ident, label, template, matrix_label, kept_label, *,
             material=MaterialKind.MOLECULAR, waste_label="SPRI supernatant",
             reason="not retained by the SPRI beads"):
    matrix = graph.input(ident + "_matrix", matrix_label, MaterialKind.SELECTION)
    kept = graph.product(ident + "_kept", kept_label, material, state=template.state,
                         chemical_state=template.chemical_state)
    waste = graph.product(ident + "_waste", waste_label, MaterialKind.WASTE)
    graph.react(ident, label, StepKind.CLEANUP,
                ((template, InputRole.TEMPLATE), (matrix, InputRole.SELECTION)), (kept, waste))
    graph.discard(waste, reason)
    reviewed.extend((ident + "_matrix", ident, ident + "_kept"))
    return kept


def protocol_graph() -> ProtocolGraph:
    source = ("Gierahn et al., Nat Methods 14:395 (2017), doi:10.1038/nmeth.4179; "
              "Supplementary Table 1 (MOESM237) and " + MASTER)
    graph = ProtocolGraph("Seq-Well", authority=source)
    reviewed = []
    cells = graph.input("cells", "single-cell suspension loaded onto bead-loaded arrays",
                        MaterialKind.BIOLOGICAL, primary=True)
    beads = graph.input("barcoded_beads", "barcoded capture beads (Supplementary Table 1, oligo 1)",
                        MaterialKind.ADAPTER, state=tuple(bead_primer()))
    membrane = graph.input("membrane", "plasma-treated polycarbonate membrane, clamped 37 °C 30 min",
                           MaterialKind.CONDITION)
    sealed = graph.product("sealed_wells", "membrane-sealed microwells holding cells over beads",
                           MaterialKind.MOLECULAR)
    empty_wells = graph.product("empty_wells", "unproductive cell/bead loading outcomes",
                                MaterialKind.WASTE)
    graph.react("seal_wells", "Load cells onto bead-loaded arrays and seal with the membrane",
                StepKind.PARTITION,
                ((cells, InputRole.TEMPLATE), (membrane, InputRole.CONDITION)),
                (sealed, empty_wells))
    graph.discard(empty_wells, "wells without a productive cell-bead pairing do not yield library")
    lysis = graph.input("lysis", "guanidine thiocyanate lysis buffer with Sarkosyl and "
                        "beta-mercaptoethanol, 20 min rotation", MaterialKind.CONDITION)
    lysate = graph.product("well_lysate", "membrane-retained cellular RNA in each well",
                           MaterialKind.MOLECULAR)
    graph.react("lyse", "Lyse cells through the semipermeable membrane",
                StepKind.PERMEABILIZATION,
                ((sealed, InputRole.TEMPLATE), (lysis, InputRole.CONDITION)), (lysate,))
    hyb = graph.input("hybridization", "hybridization buffer, 40 min rotation", MaterialKind.CONDITION)
    captured = graph.product("captured_rna", "microwell-confined bead-captured poly(A) RNA",
                             MaterialKind.MOLECULAR, state=capture_scene())
    graph.react("hybridize", "Hybridize released poly(A) RNA to the bead oligo-dT",
                StepKind.HYBRIDIZATION,
                ((lysate, InputRole.TEMPLATE), (beads, InputRole.STRUCTURAL),
                 (hyb, InputRole.CONDITION)), (captured,))
    removal_source = MASTER + ", Bead Removal steps 1–13, pp. 18–21"
    wash = graph.input("bead_recovery_wash_buffer", "Array wash buffer", MaterialKind.CONDITION)
    washed_wells = graph.product("washed_wells", "Washed wells with captured beads",
                                 MaterialKind.MOLECULAR, state=captured.state)
    hybridization_waste = graph.product("hybridization_waste", "Removed hybridization buffer",
                                        MaterialKind.WASTE)
    graph.react("wash_wells_for_recovery", "Replace the hybridization buffer and rock the array",
                StepKind.CLEANUP, ((captured, InputRole.TEMPLATE), (wash, InputRole.CONDITION)),
                (washed_wells, hybridization_waste), source=removal_source)
    graph.discard(hybridization_waste, "Removed before taking off the membrane.")
    open_wells = graph.product("open_wells", "Unsealed array retaining the capture beads",
                               MaterialKind.MOLECULAR, state=captured.state)
    removed_membrane = graph.product("removed_membrane", "Peeled polycarbonate membrane",
                                     MaterialKind.WASTE)
    graph.react("peel_membrane", "Peel the membrane from the washed array",
                StepKind.CLEANUP, ((washed_wells, InputRole.TEMPLATE),),
                (open_wells, removed_membrane), source=removal_source, changes_molecule=False)
    graph.discard(removed_membrane, "Removed before inverting and spinning the array.")
    recover = graph.input("bead_removal", "Inverted array on a lifter slip in wash buffer",
                          MaterialKind.SELECTION)
    suspension = graph.product("recovered_bead_suspension", "Beads recovered in wash buffer",
                                MaterialKind.MOLECULAR, state=captured.state)
    array_waste = graph.product("array_waste", "Array and lifter slip after bead recovery",
                                MaterialKind.WASTE)
    graph.react("spin_off_beads", "Spin beads out of the inverted array and collect the suspension",
                StepKind.CLEANUP, ((open_wells, InputRole.TEMPLATE), (recover, InputRole.SELECTION)),
                (suspension, array_waste), source=removal_source)
    graph.discard(array_waste, "Removed after rinsing and collecting the dislodged beads.")
    pelleting = graph.input("bead_pelleting", "Conical tube centrifugation and buffer removal",
                            MaterialKind.CONDITION)
    recovered = graph.product("recovered_beads", "recovered beads carrying hybridized mRNA",
                              MaterialKind.MOLECULAR, state=captured.state)
    excess_buffer = graph.product("excess_bead_recovery_buffer", "Aspirated wash buffer",
                                  MaterialKind.WASTE)
    graph.react("recover_beads", "Pellet the collected beads and transfer them in retained wash buffer",
                StepKind.CLEANUP,
                ((suspension, InputRole.TEMPLATE), (pelleting, InputRole.CONDITION)),
                (recovered, excess_buffer), source=removal_source)
    graph.discard(excess_buffer, "Aspirated before the retained suspension is transferred.")
    graph.declare_reviewed_scope((
        "bead_recovery_wash_buffer", "wash_wells_for_recovery", "peel_membrane",
        "spin_off_beads", "bead_pelleting",
    ), removal_source)
    tso_input = graph.input("tso", "template-switching oligo (Supplementary Table 1, oligo 2)",
                            MaterialKind.OLIGO, state=tuple(tso()))
    reverse_transcriptase = graph.input(
        "reverse_transcriptase", "Maxima H− RT in Maxima RT buffer with 4% Ficoll PM-400, "
        "RT 30 min then 52 °C 90 min", MaterialKind.CATALYST)
    first = graph.product("first_strand", first_strand().name, MaterialKind.MOLECULAR,
                          state=switched_view(first_strand(), bead=True))
    graph.react("reverse_transcribe", "Extend the bead oligo-dT into barcoded first-strand cDNA",
                StepKind.REVERSE_TRANSCRIPTION,
                ((recovered, InputRole.TEMPLATE), (recovered, InputRole.SELF_PRIMER),
                 (reverse_transcriptase, InputRole.CATALYST)), (first,))
    native = wta_product()
    switched = graph.product("template_switched", native.name, MaterialKind.MOLECULAR,
                             state=switched_view(native, bead=True), chemical_state=native,
                             inferred=True)
    graph.react("template_switch", "INFERRED junction — switch template onto the TSO in the same RT mix",
                StepKind.TEMPLATE_SWITCHING,
                ((first, InputRole.TEMPLATE), (tso_input, InputRole.STRUCTURAL),
                 (reverse_transcriptase, InputRole.CATALYST)), (switched,))
    graph.annotate(DetailView("template_switch", "Representative template-switch pairing",
                              "Three untemplated C residues illustrate pairing to the ordered "
                              "rGrGrG tail. Actual addition and switching success vary.",
                              state=template_switch_scene()))
    washed = _cleanup(graph, reviewed, "rt_wash", "Wash beads in TE-TW / TE-SDS", switched,
                      "TE-TW, TE-SDS, TE-TW washes", "washed bead-bound cDNA",
                      waste_label="RT mix and free TSO", reason="removed in bead washes")
    exo = graph.input("exo1", "Exonuclease I (NEB M0293S), 37 °C 5 min then 45 min with rotation", MaterialKind.CATALYST)
    trimmed = graph.product("exo_trimmed", "bead cDNA after Exo I", MaterialKind.MOLECULAR,
                            state=washed.state, chemical_state=washed.chemical_state)
    exo_waste = graph.product("exo_waste", "Exo I digestion fragments from unextended primers",
                              MaterialKind.MOLECULAR)
    graph.react("exo_digest", "Exo I removes unextended bead oligos", StepKind.DIGESTION,
                ((washed, InputRole.TEMPLATE), (exo, InputRole.CATALYST)), (trimmed, exo_waste))
    exo_wash = graph.input("exo_wash_buffer", "TE-SDS and TE-TW washes, then water before WTA",
                           MaterialKind.SELECTION)
    wta_input = graph.product("wta_input", "washed bead-bound cDNA entering WTA",
                              MaterialKind.MOLECULAR, state=trimmed.state,
                              chemical_state=trimmed.chemical_state)
    wash_waste = graph.product("exo_wash_waste", "separated Exo I and pre-WTA wash fractions",
                                MaterialKind.WASTE)
    graph.react("exo_wash", "Wash the digested bead reaction before WTA",
                StepKind.CLEANUP, ((trimmed,InputRole.TEMPLATE),(exo_waste,InputRole.TEMPLATE),
                                   (exo_wash,InputRole.SELECTION)), (wta_input,wash_waste),
                source=MASTER)
    graph.discard(wash_waste, "physical wash fractions removed before WTA")
    count_source = "Original Seq-Well Master Protocol v1.0, WTA steps 3–7"
    count_sample = graph.product("beads_for_count", "20 µL bead-count aliquot", MaterialKind.QC)
    production_beads = graph.product("beads_for_wta", "Beads retained for WTA",
                                    MaterialKind.MOLECULAR, state=wta_input.state,
                                    chemical_state=wta_input.chemical_state)
    graph.react("allocate_bead_count", "Withdraw a separate bead-count aliquot",
                StepKind.SPLIT, ((wta_input, InputRole.TEMPLATE),),
                (count_sample, production_beads), changes_molecule=False, source=count_source)
    counter = graph.input("hemocytometer", "Hemocytometer and bead counting solution",
                          MaterialKind.CONDITION, source=count_source)
    counted = graph.product("bead_count_result", "Analytical bead count", MaterialKind.QC)
    graph.react("count_beads", "Count the withdrawn beads with a hemocytometer",
                StepKind.GENERIC, ((count_sample, InputRole.TEMPLATE),
                                   (counter, InputRole.CONDITION)),
                (counted,), changes_molecule=False, source=count_source)
    graph.mark_terminal(Terminal(counted.id, Disposition.QC, "Independent analytical aliquot."))
    graph.declare_reviewed_scope(("allocate_bead_count", "hemocytometer", "count_beads"), count_source)
    primer_reference = Construct([seg("SMART handle", SMART_PCR, "tso")],
                                 name="SMART PCR primer")
    smart = graph.input("smart_primer", "SMART PCR primer (Supplementary Table 1, oligo 3)",
                        MaterialKind.OLIGO, state=primer_reference, chemical_state=primer_reference)
    preamp_pol = graph.input("preamp_polymerase",
                             "KAPA HiFi HotStart ReadyMix, 1,500–2,000 beads per 50 µL; "
                             "4 cycles (65 °C) + 9–12 cycles (67 °C)", MaterialKind.CATALYST)
    wta_duplex, wta_assembly = prepare_wta_duplex(graph, production_beads, smart, preamp_pol)
    amplified = graph.product("amplified_cdna", "amplified full-length barcoded cDNA",
                              MaterialKind.MOLECULAR, state=wta_assembly)
    graph.react("preamp", "Whole-transcriptome amplification",
                StepKind.PCR,
                ((wta_duplex,InputRole.TEMPLATE), (smart,InputRole.STRUCTURAL),
                 (preamp_pol,InputRole.CATALYST)), (amplified,),
                geometry=PCRGeometry.symmetric(
                    wta_assembly, PCRPrimer("SMART PCR primer", SMART_PCR),
                    statement="The published SMART primer faces inward at both ends "
                              "after the modeled founding copies."))
    wta_source = "Seq-Well Master Protocol v1.0, WTA product purification and analysis"
    other_wta = graph.input("other_wta_reactions", "Other amplified reactions assigned to the WTA pool",
                            MaterialKind.MOLECULAR, source=wta_source)
    wta_pool = graph.product("wta_pool", "Combined WTA reactions before purification",
                             MaterialKind.MOLECULAR, state=amplified.state)
    graph.react("pool_wta_reactions", "Pool WTA reactions before bead purification", StepKind.POOL,
                ((amplified, InputRole.TEMPLATE), (other_wta, InputRole.TEMPLATE)), (wta_pool,),
                source=wta_source, changes_molecule=False)
    wta_clean = _cleanup(graph, reviewed, "wta_spri", "Purify pooled WTA product (0.6× SPRI)",
                         wta_pool, "AMPure SPRI 0.6×, elution in 10% of the starting volume",
                         "purified WTA cDNA (1–2 kb average)")
    qc = graph.product("wta_qc_sample", "BioAnalyzer sample of purified WTA cDNA", MaterialKind.QC)
    retained_wta = graph.product("retained_wta", "Purified WTA cDNA retained for library preparation",
                                 MaterialKind.MOLECULAR, state=wta_clean.state)
    graph.react("allocate_wta_qc", "Withdraw a BioAnalyzer aliquot from the purified WTA pool",
                StepKind.SPLIT, ((wta_clean, InputRole.TEMPLATE),), (qc, retained_wta),
                source=wta_source, changes_molecule=False)
    graph.mark_terminal(Terminal(qc.id, Disposition.QC, "Used for the post-WTA fragment-size check."))
    graph.declare_reviewed_scope((other_wta.id, "pool_wta_reactions", "allocate_wta_qc"), wta_source)
    tagmentation_source = "2017 Seq-Well Master Protocol v1.0, Tagmentation of cDNA step 2"
    tagmentation_aliquot = graph.product(
        "tagmentation_aliquot", "750 pg of purified WTA cDNA for tagmentation",
        MaterialKind.MOLECULAR, state=retained_wta.state)
    residual_wta = graph.product(
        "residual_wta", "WTA cDNA outside the tagmentation withdrawal",
        MaterialKind.MOLECULAR, state=retained_wta.state)
    graph.react("allocate_tagmentation_cdna", "Withdraw the 750 pg library input",
                StepKind.SPLIT, ((retained_wta, InputRole.TEMPLATE),),
                (tagmentation_aliquot, residual_wta), changes_molecule=False,
                source=tagmentation_source)
    graph.mark_terminal(Terminal(
        residual_wta.id, Disposition.UNRESOLVED,
        "The protocol selects an aliquot. The remaining quantity and its fate are unassigned."))
    graph.declare_reviewed_scope(("allocate_tagmentation_cdna",), tagmentation_source)
    atm = graph.input("atm", "One Nextera XT ATM preparation", MaterialKind.MOLECULAR)
    transposome = graph.product("transposome", "Adapter contribution of the Nextera XT ATM stock",
                                MaterialKind.ADAPTER)
    tn5 = graph.product("tn5", "Tn5 catalyst contribution of the same Nextera XT ATM stock",
                        MaterialKind.CATALYST)
    graph.react("atm_components", "Identify co-present contributions of the ATM stock",
                StepKind.GENERIC, ((atm, InputRole.TEMPLATE),), (transposome, tn5),
                changes_molecule=False)
    tagmentation_buffer = graph.input("tagmentation_buffer", "Separately added Nextera XT TD buffer",
                                     MaterialKind.CONDITION)
    tagged = graph.product("selected_tagmented", selected_tagmented_strand().name,
                           MaterialKind.MOLECULAR, state=selected_tagmented_strand())
    other = graph.product("other_tagmented", "tagmented fragments without the bead-end SMART handle "
                          "(internal fragments and TSO-end fragments)", MaterialKind.MOLECULAR)
    graph.react("tagment", "Tagment the WTA cDNA with Nextera XT at 55 °C for 5 min", StepKind.TAGMENTATION,
                ((tagmentation_aliquot, InputRole.TEMPLATE), (transposome, InputRole.STRUCTURAL),
                 (tn5, InputRole.CATALYST), (tagmentation_buffer, InputRole.CONDITION)),
                (tagged, other))
    neutralization_buffer = graph.input("neutralization_buffer", "Nextera XT Neutralization Buffer",
                                        MaterialKind.CONDITION)
    neutralized = graph.product("neutralized_tagmented", "Neutralized tagmentation reaction",
                                MaterialKind.MOLECULAR, state=tagged.state,
                                chemical_state=tagged.state)
    graph.react("neutralize_tagmentation", "Neutralize tagmentation before adding the PCR reagents",
                StepKind.QUENCHING,
                ((tagged, InputRole.TEMPLATE), (other, InputRole.TEMPLATE),
                 (neutralization_buffer, InputRole.CONDITION)), (neutralized,))
    p5 = graph.input("p5_primer", "New-P5-SMART PCR hybrid oligo (Supplementary Table 1, oligo 4)",
                     MaterialKind.OLIGO, state=tuple(p5_hybrid()))
    p7_sequence = il.P7 + "N" * 8 + nx.S7
    p7 = graph.input("p7_primer", "Nextera N70X index oligo (Illumina)", MaterialKind.OLIGO)
    library_pol = graph.input("library_polymerase", "Nextera PCR mix, 12 cycles (95/55/72 °C)",
                              MaterialKind.CATALYST)
    final = final_library()
    library = graph.product("library", final.name + " with co-carried material",
                            MaterialKind.LIBRARY, state=final)
    graph.react("library_pcr", "Select the bead-end fragment and add P5/P7",
                StepKind.PCR,
                ((neutralized, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                 (p7, InputRole.STRUCTURAL), (library_pol, InputRole.CATALYST)), (library,),
                geometry=PCRGeometry.exact(
                    neutralized.chemical_state, PCRPrimer("P5-SMART", P5_HYBRID, anneal_nt=len(SMART_PCR)+2),
                    PCRPrimer("indexed N7", p7_sequence, anneal_nt=len(nx.S7)),
                    statement="Supplementary Table 1 prints the selective P5-SMART primer; the N70X family is Illumina's Nextera index primer."))
    clean = _cleanup(graph, reviewed, "library_spri", "Purify the library (0.6× SPRI)", library,
                     "AMPure SPRI 0.6×, 13 µL elution", "Seq-Well sequencing library (650–750 bp average)",
                     material=MaterialKind.LIBRARY)
    qc_source = f"{MASTER}, final library purification and analysis, p. 26, steps 2–5."
    retained_library = graph.product("retained_library", "Library retained for sequencing",
                                     MaterialKind.LIBRARY, state=final)
    assay = graph.product("final_size_aliquot", "1 µL aliquot for BioAnalyzer sizing",
                          MaterialKind.QC, source=qc_source)
    graph.react("allocate_final_qc", "Withdraw a sizing aliquot before sequencing",
                StepKind.SPLIT, ((clean, InputRole.TEMPLATE),), (retained_library, assay),
                changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(assay.id, Disposition.QC,
                                 "BioAnalyzer High Sensitivity Chip on a separate aliquot."))
    graph.declare_reviewed_scope(("allocate_final_qc", retained_library.id), qc_source)
    lengths = {"Read 1": 20, "Index 1 (i7)": 8, "Read 2": 50}
    loading_source = f"{MASTER}, NextSeq 500 loading, p. 27."
    alkali = graph.input("library_denaturant", "Sodium hydroxide for library denaturation",
                         MaterialKind.CONDITION, source=loading_source)
    strand_pair = Scene()
    strand_pair.strand("library strand", final.segments, label="Denatured library strand")
    strand_pair.strand("complement", complement_segments(final.segments), label="Reciprocal strand in same stock")
    top_scene = Scene()
    top_scene.strand("library strand", final.segments, label="Denatured library strand")
    bottom_scene = Scene()
    bottom_scene.strand("complement", complement_segments(final.segments), label="Reciprocal strand")
    strand = graph.product("denatured_library_strand", "Library strand in denatured preparation",
                           MaterialKind.MOLECULAR, state=top_scene)
    complement = graph.product("denatured_library_complement", "Reciprocal strand in same preparation",
                               MaterialKind.MOLECULAR, state=bottom_scene)
    graph.react("denature_library_for_loading", "Denature the paired library strands",
                StepKind.STRAND_SEPARATION, ((retained_library, InputRole.TEMPLATE), (alkali, InputRole.CONDITION)),
                (strand, complement), source=loading_source)
    tris = graph.input("nextseq_tris", "Tris-HCl for neutralization", MaterialKind.CONDITION,
                       source=loading_source)
    neutralized = graph.product("nextseq_neutralized", "Neutralized denatured library",
                                MaterialKind.LIBRARY, state=strand_pair)
    graph.react("neutralize_denatured_library", "Neutralize the denatured library with Tris-HCl",
                StepKind.GENERIC, ((strand, InputRole.TEMPLATE), (complement, InputRole.TEMPLATE),
                                   (tris, InputRole.CONDITION)),
                (neutralized,), changes_molecule=False, source=loading_source)
    first_ht1 = graph.input("nextseq_first_ht1", "HT1 for the first dilution",
                            MaterialKind.CONDITION, source=loading_source)
    stock = graph.product("nextseq_dilution_stock", "20 pM intermediate library dilution",
                          MaterialKind.LIBRARY, state=neutralized.state)
    graph.react("dilute_neutralized_library", "Dilute the neutralized library to 20 pM",
                StepKind.GENERIC, ((neutralized, InputRole.TEMPLATE), (first_ht1, InputRole.CONDITION)),
                (stock,), changes_molecule=False, source=loading_source)
    aliquot = graph.product("nextseq_dilution_aliquot", "Aliquot transferred to the final dilution tube",
                            MaterialKind.LIBRARY, state=stock.state)
    balance = graph.product("nextseq_dilution_balance", "Intermediate dilution outside the final tube",
                            MaterialKind.LIBRARY, state=stock.state)
    graph.react("allocate_nextseq_dilution", "Transfer an aliquot of the 20 pM dilution to a new tube",
                StepKind.SPLIT, ((stock, InputRole.TEMPLATE),), (aliquot, balance),
                changes_molecule=False, source=loading_source)
    graph.mark_terminal(Terminal(balance.id, Disposition.UNRESOLVED,
                                 "The Master Protocol does not assign the remaining stock."))
    loading_buffer = graph.input("nextseq_buffer", "HT1 for the final loading dilution",
                                 MaterialKind.CONDITION, source=loading_source)
    loading_stock = graph.product("nextseq_loading_stock", "NextSeq library at the recommended loading concentration",
                                  MaterialKind.LIBRARY, state=aliquot.state)
    graph.react("prepare_denatured_library", "Dilute the transferred aliquot to the recommended 2.2 pM",
                StepKind.GENERIC, ((aliquot, InputRole.TEMPLATE), (loading_buffer, InputRole.CONDITION)),
                (loading_stock,), changes_molecule=False, source=loading_source)
    custom_read1 = graph.input("custom_nextseq_read1", "Custom NextSeq Read 1 primer",
                               MaterialKind.OLIGO,
                               state=Construct([Segment("Seq-Well Read 1", CUSTOM_R1)]),
                               source="Seq-Well Supplementary Table 1, oligo 5, and Illumina "
                                      "15057456 v01, pp. 5–8, custom Read 1 cartridge position.")
    loaded = graph.product("nextseq_library", "Seq-Well library presented for NextSeq acquisition",
                           MaterialKind.LIBRARY, state=loading_stock.state)
    graph.react("submit_nextseq_library", "Present the diluted library and separate custom Read 1 primer",
                StepKind.GENERIC, ((loading_stock, InputRole.TEMPLATE),
                                   (custom_read1, InputRole.STRUCTURAL)), (loaded,),
                changes_molecule=False, source=loading_source)
    graph.declare_reviewed_scope(("library_denaturant", "denature_library_for_loading",
                                  tris.id, "neutralize_denatured_library", first_ht1.id,
                                  "dilute_neutralized_library", "allocate_nextseq_dilution", loading_buffer.id,
                                  "prepare_denatured_library", loading_stock.id,
                                  custom_read1.id, "submit_nextseq_library", loaded.id), loading_source)
    sequenced = Construct(loaded.state.strands["library strand"].segs,
                          name="Selected strand in the Seq-Well NextSeq loading stock")
    graph.sequence(loaded, SequencingPlan(
        library=sequenced, primers=SEQ_PRIMERS, acquired_roles=tuple(lengths), read_lengths=lengths,
        read_length_basis="recommended",
        read_uses={"Read 1": "extract", "Index 1 (i7)": "demultiplex", "Read 2": "include"},
        limitation="The original HEK293 population experiment names a NextSeq 500. The Master "
                   "Protocol specifies the custom Read 1 primer and an eight-cycle index read "
                   "for multiplexed libraries."))
    reviewed.extend((
        "cells", "barcoded_beads", "membrane", "seal_wells", "lysis", "lyse",
        "well_lysate", "hybridization", "hybridize", "bead_removal", "recover_beads", "reverse_transcriptase",
        "reverse_transcribe", "tso", "template_switch", "exo1", "exo_digest", "exo_wash", "exo_wash_buffer", "exo_wash_waste", "wta_input", "smart_primer", "smart_first", "smart_first_product",
        "smart_second", "smart_second_product",
        "preamp_polymerase", "preamp", "atm", "atm_components", "transposome", "tn5", "tagmentation_buffer", "tagment",
        "neutralization_buffer", "neutralize_tagmentation", "p5_primer", "p7_primer",
        "library_polymerase", "library_pcr", "library"))
    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()
