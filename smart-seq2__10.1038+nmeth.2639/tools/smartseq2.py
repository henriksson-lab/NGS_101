"""SMART-seq2 molecular declarations, reaction graph, and public page.

Protocol pages that explicitly inherit SMART-seq2 should construct the branch here
instead of restating its oligos or calling them unavailable.
"""
from __future__ import annotations

from chemdraw import (Construct, Scene, Segment, annotation_rows, feature,
                      panel, revcomp, complement_segments)
from illumina import P5, P7, P7_RC
import nextera as nx
from end_combinations import (EndCombinationGeometry, EndProductGroup,
                              LoadedEnd, LoadedEndPool)
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
import rt
import seqprimers as sp
from page import head, info
from protocol_graph import (AnnotationSlot, Disposition, Highlight, InputRole, MaterialKind, MolecularRelation,
                            ProtocolGraph, SequencingPlan, SourceClaim,
                            SourceDiscrepancy, StepKind, Terminal)
from protocol_model import molecule, role
from protocol_views import (OligoEntry, OligoSection, PrimerBindingSection,
                            assemble_page)

DT_LEN = 30
DT_ANCHOR = "VN"
DT_LINKER = "AC"
TSO_LINKER = "ACAT"
OLIGO_DT = rt.oligo_dt(DT_LEN, DT_ANCHOR, rt.SMART_HANDLE + DT_LINKER)
TSO = rt.SMART_HANDLE + TSO_LINKER + rt.TSO_G_TAIL_LNA
ISPCR = rt.SMART_HANDLE
SEQ_PRIMERS = tuple(sp.NEXTERA[k] for k in ("R1", "I1", "I2", "R2"))
DOI = "10.1038/nmeth.2639"
PAGE_FILE = "smart-seq2.html"
PPC_SOURCE = "https://patents.google.com/patent/US20180127804A1/en"
PPC_REFERENCE = (
    "Dean et al., US20180127804A1, Fig. 1d and SEQ IDs 193–196. "
    "Example 1 names Nextera FC-121-1031 and uses IDT-ordered primers."
)
PPC_P5 = PCRPrimer("PPC i5 terminal", "AATGATACGGCGACCACCGA", anneal_nt=20, inferred=True)
PPC_P7 = PCRPrimer("PPC i7 terminal", "CAAGCAGAAGACGGCATACGA", anneal_nt=21, inferred=True)
TEMPLATE_SWITCH_CAPTION = (
    "INFERRED — Template-switch at the transcript 5-prime end; the TSO "
    "linker's final AT is the Nature Protocols form, not the defining paper's")


def defining_tso_linker() -> list[Segment]:
    """The 2013 AC bases and later AT extension, with their distinct evidence."""
    if not TSO_LINKER.startswith(DT_LINKER):
        raise ValueError("the later TSO linker must extend the published AC linker")
    return [Segment("AC", DT_LINKER),
            Segment("AT", TSO_LINKER[len(DT_LINKER):], inferred=True)]


def drawn_tso() -> list[Segment]:
    """The 2013 source boundary as segments for the template-switch state."""
    return [Segment("H", rt.SMART_HANDLE, "tso"),
            *defining_tso_linker(), Segment("rGrG", "GGG", "tso")]


def drawn_preamp_template(body_nt: int, poly_a_nt: int) -> Construct:
    """Source-marked cDNA state used by the Smart-seq2 reaction graph."""
    if body_nt < 1 or poly_a_nt != DT_LEN:
        raise ValueError("drawn cDNA needs a body and the published dT30 tail")
    link = defining_tso_linker()
    return Construct([
        Segment("H5", rt.SMART_HANDLE, "tso"),
        Segment("TSO linker", link[0].top),
        Segment("TSO linker AT", link[1].top, inferred=True),
        Segment("GGG", "GGG", "tso"),
        Segment("body", "X" * body_nt, placeholder=True),
        Segment("B", "B", placeholder=True),
        Segment("polyA", "A" * poly_a_nt),
        Segment("GT", revcomp(DT_LINKER)),
        Segment("H3", revcomp(rt.SMART_HANDLE), "tso"),
    ], name="SMART-seq full-length cDNA before ISPCR")


def final_library() -> Construct:
    """Heterologous Nextera fragment after index PCR; no internal UMI."""
    return Construct([
        Segment("Illumina P5", P5, "p5"),
        Segment("i5", "N" * 8, placeholder=True,
                feature=feature("sample_index_i5", "sample_index", "unknown")),
        Segment("s5", nx.S5, "s5"), Segment("ME", nx.ME, "me"),
        Segment("cDNA", "XXXXXXXX...XXXXXXXX", placeholder=True),
        Segment("ME ", nx.ME_RC, "me"), Segment("s7", nx.S7_RC, "s7"),
        Segment("i7", "N" * 8, placeholder=True,
                feature=feature("sample_index_i7", "sample_index", "unknown")),
        Segment("Illumina P7", P7_RC, "p7"),
    ], name="SMART-seq2 library")


def protocol_graph() -> ProtocolGraph:
    # The published predecessor supplies molecular drawing scenes used by this method.
    import sys
    from pathlib import Path
    family = Path(__file__).resolve().parents[2] / "smart-seq__10.1038+nbt.2282" / "tools"
    sys.path.insert(0, str(family))
    from smartseq_states import BODY, POLYA, gap_filled, mrna, ss2_rt, tagmented
    protocol, doi = "SMART-seq2", DOI
    source = f"Defining source: doi:{doi}"
    graph = ProtocolGraph(protocol, authority=source)
    initial = Scene(); initial.strand("mRNA", mrna())
    mrna = graph.input("mrna", "single-cell poly(A) RNA", MaterialKind.MOLECULAR,
                       state=initial, primary=True)

    priming, first_scene, switch_scene = ss2_rt(protocol)
    rt_label = "Anchored oligo-dT30VN primer, 1 µL of 10 µM (Biomers)"
    tso_label = ("SMART-seq2 LNA template-switch oligo rGrG+G, 1 ul of 10 uM "
                 "(Supplementary Table 4)")
    preamp_template = drawn_preamp_template(BODY, POLYA)

    primer_parts = priming.strands["oligo-dT"].segs
    primer_state = Construct(primer_parts, name="Anchored oligo-dT30VN primer")
    rt_primer = graph.input("rt_primer", rt_label, MaterialKind.OLIGO,
                            state=primer_state)
    rt_source = "Picelli et al. (2013), Online Methods, Reverse transcription"
    dntps = graph.input("rt_dntps", "1 µL of 10 mM pooled dNTP mix", MaterialKind.MOLECULAR,
                        source=rt_source)
    denature_conditions = graph.input("rt_denature_conditions", "72 °C for 3 min, then ice",
                                     MaterialKind.CONDITION, source=rt_source)
    priming_view = Scene()
    priming_view.strand("mRNA", initial.strands["mRNA"].segs)
    priming_view.anneal("oligo-dT", primer_parts, to="mRNA", pair=("dT", "polyA"),
                       label="Representative chilled priming contact")
    prepared = graph.product("prepared_rt_input", "RNA heated with anchored primer and dNTPs",
                             MaterialKind.MOLECULAR, state=priming_view, inferred=True)
    prepared_primer = graph.product("prepared_rt_primer", "Anchored primer already added",
                                    MaterialKind.OLIGO, state=rt_primer.state)
    prepared_dntps = graph.product("prepared_rt_dntps", "dNTPs already added", MaterialKind.MOLECULAR)
    graph.react("prepare_rt_input", "Heat RNA with the anchored primer and dNTPs before adding RT",
                StepKind.THERMAL_TREATMENT,
                ((mrna, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL),
                 (dntps, InputRole.STRUCTURAL), (denature_conditions, InputRole.CONDITION)),
                (prepared, prepared_primer, prepared_dntps), changes_molecule=False, source=rt_source,
                reason="The representative priming contact illustrates the chilled preparation. "
                       "The source does not assign individual occupied molecules.")
    graph.declare_reviewed_scope(("rt_dntps", "rt_denature_conditions", "prepare_rt_input"), rt_source)
    # Online Methods "Reverse transcription" (deferred-followup-03) with Supplementary
    # Tables 3-5: SSRTII (Invitrogen 18064-014), 1 M betaine, 0.9 ul of 100 mM MgCl2
    # added (Table 3 column: 12 mM), no purification after RT.
    reverse_transcriptase = graph.input(
        "reverse_transcriptase", "SuperScript II reverse transcriptase (MMLV-derived)",
        MaterialKind.CATALYST)
    rt_conditions = graph.input(
        "rt_conditions",
        ("SuperScript II first-strand buffer, 0.25 ul 100 mM DTT, 2 ul 5 M betaine, 0.9 ul of 100 mM "
         "MgCl2 added (Supplementary Table 3: 12 mM); 42 degrees C 90 min, then 10 x "
         "(50 degrees C 2 min, 42 degrees C 2 min)"),
        MaterialKind.CONDITION)
    first = graph.product("first_strand", "first-strand cDNA with untemplated CCC",
                          MaterialKind.MOLECULAR, state=first_scene)
    graph.react("reverse_transcription",
                "Reverse-transcribe from the anchored poly(dT) primer",
                StepKind.REVERSE_TRANSCRIPTION,
                ((prepared, InputRole.TEMPLATE), (prepared_primer, InputRole.STRUCTURAL),
                 (prepared_dntps, InputRole.STRUCTURAL), (reverse_transcriptase, InputRole.CATALYST),
                 (rt_conditions, InputRole.CONDITION)), (first,))

    tso = graph.input("tso", tso_label, MaterialKind.OLIGO, state=switch_scene)
    switched_strand = Construct(complement_segments(preamp_template.segments),
                               name="Template-switched antisense cDNA")
    switched_view = Scene()
    switched_view.strand("switched cDNA", list(switched_strand))
    carried_rna = first.state.strands["mRNA"].segs
    switched = graph.product("switched", "template-switched full-length cDNA",
                             MaterialKind.MOLECULAR, state=switched_view, chemical_state=switched_strand)
    retained_rna = graph.product("retained_rt_rna", "RNA remains in the unpurified RT mixture",
                                 MaterialKind.MOLECULAR, state=molecule("Source RNA", carried_rna))
    switch_label = TEMPLATE_SWITCH_CAPTION
    graph.react("template_switch", switch_label,
                StepKind.TEMPLATE_SWITCHING,
                ((first, InputRole.TEMPLATE), (tso, InputRole.STRUCTURAL),
                 (reverse_transcriptase, InputRole.CATALYST)), (switched, retained_rna))

    rt_source = "Picelli et al. (2013), Online Methods, Reverse transcription and PCR preamplification"
    inactivation_heat = graph.input("rt_inactivation_heat", "70 °C heat treatment for 15 minutes",
                                    MaterialKind.CONDITION, source=rt_source)
    inactivated_rt = graph.product("heated_switched_cdna",
                                   "Template-switched cDNA in the heat-inactivated RT mixture",
                                   MaterialKind.MOLECULAR, state=switched.state,
                                   chemical_state=switched.chemical_state)
    heated_rna = graph.product("heated_rt_rna", "Co-carried RNA after RT heat treatment",
                               MaterialKind.MOLECULAR, state=retained_rna.state)
    graph.react("inactivate_rt", "Heat-inactivate reverse transcriptase before preamplification",
                StepKind.THERMAL_TREATMENT,
                ((switched, InputRole.TEMPLATE), (retained_rna, InputRole.TEMPLATE),
                 (inactivation_heat, InputRole.CONDITION)),
                (inactivated_rt, heated_rna), changes_molecule=False, source=rt_source)
    graph.declare_reviewed_scope(("rt_inactivation_heat", "inactivate_rt"), rt_source)

    preamp_polymerase = graph.input(
        "preamp_polymerase",
        ("KAPA HiFi HotStart ReadyMix added to the heat-inactivated RT mixture; 98 degrees C 3 min, 18 cycles "
         "for cells (98 degrees C 15 s, 67 degrees C 20 s, 72 degrees C 6 min), 72 degrees C 5 min"),
        MaterialKind.CATALYST)
    ispcr = graph.input("ispcr", "ISPCR primer (1 ul of 10 uM; Online Methods) at both cDNA ends",
                        MaterialKind.OLIGO, state=Construct([Segment("ISPCR", ISPCR)]))
    first_extension = PrimerExtension(inactivated_rt.chemical_state, ispcr.state, len(ISPCR),
                                      "ISPCR extends the copied TSO handle on first-strand cDNA.")
    first_duplex = first_extension.product("Representative first ISPCR copy")
    paired_view = Scene()
    paired_view.strand("ISPCR copy", list(first_duplex))
    paired_view.anneal("original cDNA", list(switched_strand), to="ISPCR copy",
                       pair=(switched_strand.segments[0].name, first_duplex.segments[-1].name))
    initial_copy = graph.product("preamp_first_copy", "Representative first ISPCR copy",
                                 MaterialKind.MOLECULAR, state=paired_view,
                                 chemical_state=first_duplex)
    graph.react("copy_ispcr", "Extend ISPCR from the copied TSO handle in the PCR mix",
                StepKind.EXTENSION, ((inactivated_rt, InputRole.TEMPLATE),
                (ispcr, InputRole.STRUCTURAL), (preamp_polymerase, InputRole.CATALYST)),
                (initial_copy,), geometry=first_extension, source=rt_source)
    graph.declare_reviewed_scope(("copy_ispcr",), rt_source)
    preamp_geometry = PCRGeometry.symmetric(
        first_duplex, PCRPrimer("ISPCR", rt.SMART_HANDLE),
        statement=("The source-defined SMART handle occurs in opposite orientations "
                   "at the two cDNA ends, so one ISPCR reagent supplies both inward sites."))
    preamp_inputs = ((initial_copy, InputRole.TEMPLATE), (heated_rna, InputRole.TEMPLATE),
                     (ispcr, InputRole.STRUCTURAL),
                     (preamp_polymerase, InputRole.CATALYST))
    primer_reviewed = ["ispcr"]
    preamplified = graph.product("preamplified", "amplified full-length cDNA",
                                 MaterialKind.MOLECULAR, state=preamp_template)
    residual_rna = graph.product("rna_after_preamp", "RNA-derived material after PCR",
                                 MaterialKind.MOLECULAR,
                                 state=molecule("Possible RNA or thermal fragments",
                                                [role("RNA-derived material; integrity unassigned")]))
    graph.react("preamp", ("PCR-amplify full-length cDNA without bead purification "
                           "after RT"), StepKind.PCR,
                preamp_inputs, (preamplified, residual_rna), geometry=preamp_geometry)
    graph.mark_terminal(Terminal(residual_rna.id, Disposition.UNRESOLVED,
                                 "cDNA preamplification does not establish physical RNA removal."))
    preamp_beads = graph.input("preamp_beads", "AMPure XP beads 1:1; elution in 15 ul EB",
                               MaterialKind.SELECTION)
    amplified = graph.product("amplified", "AMPure-purified full-length cDNA",
                              MaterialKind.MOLECULAR, state=preamp_template)
    preamp_waste = graph.product("preamp_supernatant",
                                 "bead supernatant: primers, TSO and short products",
                                 MaterialKind.WASTE)
    graph.react("preamp_cleanup", "Purify pre-amplified cDNA with 1:1 AMPure XP",
                StepKind.CLEANUP,
                ((preamplified, InputRole.TEMPLATE), (preamp_beads, InputRole.SELECTION)),
                (amplified, preamp_waste))
    graph.discard(preamp_waste, "bead supernatant removed (Online Methods, PCR preamplification)")

    bioanalyzer = graph.input("preamp_bioanalyzer", "Agilent High-Sensitivity DNA chip",
                              MaterialKind.CONDITION)
    qc = graph.product("preamp_qc_aliquot", "cDNA aliquot for size distribution QC",
                       MaterialKind.QC, state=amplified.state)
    prep_cdna = graph.product("preamp_prep_stock", "Available cDNA after QC allocation",
                              MaterialKind.MOLECULAR, state=amplified.state)
    graph.react("allocate_preamp_qc", "Withdraw a cDNA aliquot for size assessment",
                StepKind.SPLIT, ((amplified, InputRole.TEMPLATE),),
                (prep_cdna, qc), changes_molecule=False)
    assessed = graph.product("preamp_size_result", "Pre-amplified cDNA size distribution",
                             MaterialKind.QC)
    graph.react("measure_preamp_size", "Measure the pre-amplified cDNA size distribution",
                StepKind.GENERIC, ((qc, InputRole.TEMPLATE), (bioanalyzer, InputRole.CONDITION)),
                (assessed,), changes_molecule=False)
    graph.mark_terminal(Terminal(assessed.id, Disposition.QC,
        "Single-cell cDNA is checked undiluted; total-RNA cDNA is checked at 1:5 dilution."))

    amount = graph.input("tagmentation_input_mass", "5 ng of purified cDNA",
                         MaterialKind.CONDITION)
    tagmentation_input = graph.product("cdna_for_tagmentation", "5 ng cDNA for tagmentation",
                                       MaterialKind.MOLECULAR, state=amplified.state)
    remainder = graph.product("untagmented_preamp_stock", "Any cDNA left outside tagmentation",
                              MaterialKind.MOLECULAR, state=amplified.state)
    graph.react("allocate_tagmentation_input", "Take 5 ng of purified cDNA for Nextera",
                StepKind.SAMPLING,
                ((prep_cdna, InputRole.TEMPLATE), (amount, InputRole.CONDITION)),
                (tagmentation_input, remainder))
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
        "The source specifies the transferred amount but leaves the amount and fate of any remainder open."))

    index_f_stock = Construct([Segment("P5", P5, "p5"),
                              Segment("i5", "N" * 8, placeholder=True),
                              Segment("s5", nx.S5, "s5")], name="N5xx primer family")
    index_r_stock = Construct([Segment("P7", P7, "p7"),
                              Segment("i7", "N" * 8, placeholder=True),
                              Segment("s7", nx.S7, "s7")], name="N7xx primer family")
    index_f_primer = PCRPrimer("N5xx", index_f_stock.top(), anneal_nt=len(nx.S5))
    index_r_primer = PCRPrimer("N7xx", index_r_stock.top(), anneal_nt=len(nx.S7))
    transposome = graph.input("transposome",
                              "s5/s7-loaded transposome, Nextera DNA sample preparation kit "
                              "(FC-121-1031)",
                              MaterialKind.ADAPTER, chemical_state=LoadedEndPool(
                                  (LoadedEnd("s5", nx.ADAPTOR_S5),
                                   LoadedEnd("s7", nx.ADAPTOR_S7)), nx.ME))
    tn5 = graph.input("tn5", ("Tagment DNA Enzyme 5 ul with 25 ul 2x Tagment DNA Buffer, "
                              "5 ng cDNA in 50 ul, 55 degrees C 5 min"), MaterialKind.CATALYST)
    tagmented_product = graph.product(
        "tagmented", "heterologous s5/s7-tagmented cDNA fragments",
        MaterialKind.MOLECULAR, state=tagmented("s5", "s7"))
    tagment_other = graph.product(
        "tagment_other", "candidate s5/s5, s7/s7 and other Tn5 products in the same reaction",
        MaterialKind.MOLECULAR)
    graph.react("tagment", "Tagment amplified cDNA with Nextera s5/s7 adapters",
                StepKind.TAGMENTATION,
                ((tagmentation_input, InputRole.TEMPLATE),
                 (transposome, InputRole.STRUCTURAL), (tn5, InputRole.CATALYST)),
                (tagmented_product, tagment_other),
                geometry=EndCombinationGeometry(
                    (index_f_primer, index_r_primer),
                    (EndProductGroup("tagmented", (("s5", "s7"),), library_eligible=True),
                     EndProductGroup("tagment_other",
                                     (("s5", "s5"), ("s7", "s7")), library_eligible=False)),
                    "index_pcr"),
                relations=(MolecularRelation.END_COMBINATIONS,))
    zymo = graph.input("zymo", "DNA Clean & Concentrator-5 column; elution in 20 ul RSB",
                       MaterialKind.SELECTION)
    tagmented_clean = graph.product("tagmented_clean", "column eluate, with dual-site fragments shown",
                                    MaterialKind.MOLECULAR, state=tagmented_product.state)
    zymo_waste = graph.product("zymo_flowthrough", "column flow-through and washes",
                               MaterialKind.WASTE)
    graph.react("tagment_cleanup", "Purify tagmented cDNA on a Zymo DCC-5 column",
                StepKind.CLEANUP,
                ((tagmented_product, InputRole.TEMPLATE), (tagment_other, InputRole.TEMPLATE),
                 (zymo, InputRole.SELECTION)),
                (tagmented_clean, zymo_waste))
    graph.discard(zymo_waste, "Column flow-through and washes are discarded. Recovery by tagmentation end class is unassigned.")

    index_polymerase = graph.input(
        "index_polymerase", "Nextera PCR Master Mix (NPM, 15 ul) shared by gap fill and cycling",
        MaterialKind.CATALYST)
    final = final_library()
    index_forward = graph.input("index_forward",
                                "Nextera Index Kit (FC-121-1011) N5xx index 2 primer, 5 ul",
                                MaterialKind.OLIGO, state=index_f_stock)
    index_reverse = graph.input("index_reverse",
                                "Nextera Index Kit (FC-121-1011) N7xx index 1 primer, 5 ul",
                                MaterialKind.OLIGO, state=index_r_stock)
    ppc = graph.input(
        "ppc", "Nextera PCR Primer Cocktail (PPC), 5 ul, inferred terminal pair",
        MaterialKind.OLIGO,
        state=tuple(Construct([Segment(primer.name, primer.sequence, tag, inferred=True)],
                              name=primer.name)
                    for primer, tag in ((PPC_P5, "p5"), (PPC_P7, "p7"))),
        source=PPC_REFERENCE, inferred=True,
    )
    index_mix = ((index_forward, InputRole.STRUCTURAL), (index_reverse, InputRole.STRUCTURAL),
                 (ppc, InputRole.STRUCTURAL), (index_polymerase, InputRole.CATALYST))
    index_source = "Picelli et al. 2013 Online Methods, Tagmentation reaction and final PCR amplification"
    index_carried = tuple(
        (graph.product(material.id + "_after_fill", material.label + " in the same reaction",
                       material.kind, state=material.state, source=material.source or index_source,
                       inferred=material.inferred), role_)
        for material, role_ in index_mix
    )
    filled_view = gap_filled()
    filled_strand = Construct(filled_view.strands["top"].segs, name="Gap-filled s5/s7 fragment")
    filled = graph.product("gap_filled", "gap-filled heterologous Nextera fragments",
                           MaterialKind.MOLECULAR, state=filled_view, chemical_state=filled_strand)
    graph.react("gap_fill", ("Fill both nine-base Tn5 gaps: 72 degrees C 3 min opening "
                             "the enrichment PCR program"),
                StepKind.EXTENSION,
                ((tagmented_clean, InputRole.TEMPLATE), *index_mix),
                (filled, *(material for material, _ in index_carried)), source=index_source)

    index_geometry = PCRGeometry.exact(
        filled.chemical_state,
        index_f_primer, index_r_primer,
        statement=("N5xx and N7xx face inward on the gap-filled s5/s7 precursor. "
                   "The same PCR mix proceeds to 98 °C for 30 s, then five cycles "
                   "of 98 °C for 10 s, 63 °C for 30 s and 72 °C for 3 min."))
    # Supplementary Table 5 costs a "TruSeq Dual Index sequencing primer kit for
    # Single Read runs" per Smart-seq2 sample: Read 1 plus both index reads.
    primers = tuple(sp.NEXTERA[k] for k in ("R1", "I1", "I2"))
    pcr_library = graph.product("pcr_library", protocol + " enrichment-PCR product",
                                MaterialKind.LIBRARY, state=final)
    graph.react("index_pcr", "Amplify and install indexed P5/P7 ends",
                StepKind.PCR,
                ((filled, InputRole.TEMPLATE), *index_carried),
                (pcr_library,), geometry=index_geometry)
    final_beads = graph.input("final_beads", "AMPure XP beads 1:1", MaterialKind.SELECTION)
    main_library = graph.product("cleaned_library", protocol + " sequencing-library molecules",
                                 MaterialKind.LIBRARY, state=final)
    final_waste = graph.product("final_supernatant", "bead supernatant after enrichment PCR",
                                MaterialKind.WASTE)
    graph.react("final_cleanup", "Purify the library with 1:1 AMPure XP", StepKind.CLEANUP,
                ((pcr_library, InputRole.TEMPLATE), (final_beads, InputRole.SELECTION)),
                (main_library, final_waste))
    graph.discard(final_waste, "bead supernatant removed")
    chip = graph.product("final_size_qc", "High-Sensitivity DNA chip sample", MaterialKind.QC)
    qubit = graph.product("final_concentration_qc", "Qubit dsDNA HS sample", MaterialKind.QC)
    retained = graph.product("quantified_library", "Purified library retained after QC",
                             MaterialKind.LIBRARY,state=final)
    graph.react("allocate_final_qc", "Reserve purified library material for sizing and quantification",
                StepKind.SPLIT,((main_library,InputRole.TEMPLATE),),(chip,qubit,retained),
                changes_molecule=False)
    qc_source = "Picelli et al. (2014), detailed protocol, steps 36–37."
    estimates = []
    for key, aliquot, assay_label, estimate_label in (
        ("size", chip, "Agilent High Sensitivity DNA chip", "Average fragment size"),
        ("concentration", qubit, "Qubit dsDNA HS assay", "Library mass concentration"),
    ):
        assay = graph.input(f"final_{key}_assay", assay_label, MaterialKind.CONDITION,
                            source=qc_source)
        spent = graph.product(f"final_{key}_measured", "Measured analytical aliquot",
                              MaterialKind.QC)
        estimate = graph.product(f"final_{key}_estimate", estimate_label, MaterialKind.CONDITION)
        graph.react(f"measure_final_{key}", "Measure " + estimate_label.lower(),
                    StepKind.GENERIC, ((aliquot, InputRole.TEMPLATE), (assay, InputRole.CONDITION)),
                    (spent, estimate), changes_molecule=False, source=qc_source)
        graph.mark_terminal(Terminal(spent.id, Disposition.QC, "Independent analytical aliquot."))
        estimates.append((estimate, InputRole.CONDITION))
    normalization = graph.input("normalization", "Dilute purified library to 2 nM",
                                MaterialKind.CONDITION)
    normalized = graph.product("normalized_library", "Diluted single-library contribution",
                               MaterialKind.LIBRARY, state=final)
    graph.react("normalize_library", "Dilute the indexed library to 2 nM",
                StepKind.GENERIC,
                ((retained, InputRole.TEMPLATE), (normalization, InputRole.CONDITION), *estimates),
                (normalized,), changes_molecule=False, source=qc_source)
    normalization_source = "Picelli et al. 2014 Nature Protocols, Library pooling, Steps 37–40"

    def verify_pool_concentration(key, stock, label):
        aliquot = graph.product(key + "_qubit_aliquot", label + " analytical aliquot",
                                MaterialKind.QC, state=stock.state)
        retained_stock = graph.product(key + "_retained", label + " physical stock retained",
                                       MaterialKind.LIBRARY, state=stock.state)
        split_id = key + "_allocate_qubit"
        graph.react(split_id, "Withdraw a separate Qubit sample",
                    StepKind.SPLIT, ((stock, InputRole.TEMPLATE),), (aliquot, retained_stock),
                    changes_molecule=False, source=normalization_source)
        assay = graph.input(key + "_qubit", "Qubit assay for " + label.lower(),
                            MaterialKind.CONDITION, source=normalization_source)
        measured = graph.product(key + "_measured_qubit", "Analytical sample used for concentration verification",
                                 MaterialKind.QC)
        concentration = graph.product(key + "_verified_concentration", "Measured concentration for adjustment",
                                      MaterialKind.CONDITION)
        measure_id = key + "_measure_qubit"
        graph.react(measure_id, "Verify concentration after dilution or pooling",
                    StepKind.GENERIC, ((aliquot, InputRole.TEMPLATE), (assay, InputRole.CONDITION)),
                    (measured, concentration), changes_molecule=False, source=normalization_source)
        graph.mark_terminal(Terminal(measured.id, Disposition.QC, "Independent analytical material."))
        adjusted = graph.product(key + "_verified_stock", label + " stock checked against 2 nM",
                                 MaterialKind.LIBRARY, state=retained_stock.state)
        update_id = key + "_adjust_if_needed"
        graph.react(update_id, "Use the measured concentration to adjust to 2 nM if needed",
                    StepKind.GENERIC, ((retained_stock, InputRole.TEMPLATE),
                                       (concentration, InputRole.CONDITION)), (adjusted,),
                    changes_molecule=False, source=normalization_source)
        graph.declare_reviewed_scope((split_id, assay.id, measure_id, update_id), normalization_source)
        return adjusted

    confirmed = verify_pool_concentration("single_library", normalized, "Diluted single-library")
    peers = graph.input("other_normalized_libraries",
                        "Independently checked 2 nM stocks with distinct N5xx/N7xx combinations",
                        MaterialKind.LIBRARY, source=normalization_source)
    library = graph.product("library", "Pooled SMART-seq2 libraries for HiSeq 2000",
                            MaterialKind.LIBRARY, state=confirmed.state)
    graph.react("pool_libraries", "Pool equal molar amounts of the independently indexed libraries",
                StepKind.POOL, ((confirmed, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)), (library,),
                changes_molecule=False, source=normalization_source)
    verified_pool = verify_pool_concentration("pooled_library", library, "Indexed pool")
    allocated = graph.product("hiseq_aliquot", "Reported 10 pmol from the indexed pool",
                              MaterialKind.LIBRARY, state=library.state)
    reserve = graph.product("pool_reserve", "Remaining pooled stock, if any", MaterialKind.LIBRARY,
                            state=library.state)
    graph.react("allocate_hiseq_submission", "Select the reported 10 pmol from the pool",
                StepKind.SPLIT, ((verified_pool, InputRole.TEMPLATE),), (allocated, reserve),
                changes_molecule=False, source=source)
    graph.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED,
                                 "The article gives the submitted amount. Any residual stock is unassigned."))
    platform = graph.input("hiseq2000", "Illumina HiSeq 2000", MaterialKind.CONDITION)
    loaded = graph.product("hiseq_submission", "Indexed library submitted for sequencing",
                           MaterialKind.LIBRARY, state=allocated.state)
    graph.react("submit_hiseq", "Submit the measured pool contribution to the sequencer",
                StepKind.GENERIC, ((allocated, InputRole.TEMPLATE), (platform, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=source)
    # Online Methods "Read alignments": Nextera dual indexes (i7+i5), HiSeq 2000,
    # "43bp reads after demultiplexing"; index cycle counts are not printed.
    graph.sequence(loaded, SequencingPlan(
        library=loaded.state, primers=primers,
        acquired_roles=tuple(p.role for p in primers),
        read_uses={"Read 1": "include", "Index 1 (i7)": "demultiplex",
                   "Index 2 (i5)": "demultiplex"},
        limitation="The article reports 43-base reads after demultiplexing, and the deposit "
                   "contains 43-base single reads. Acquired Read 1 and index cycle counts "
                   "are not established by those processed/deposited lengths."))

    reviewed = [
        "mrna", "rt_primer", "reverse_transcriptase", "rt_conditions",
        "reverse_transcription",
        "tso", "template_switch", *primer_reviewed, "preamp_polymerase", "preamp",
        "preamp_beads", "preamp_cleanup", "preamp_bioanalyzer", "allocate_preamp_qc", "measure_preamp_size",
        "tagmentation_input_mass", "allocate_tagmentation_input", "transposome", "tn5", "tagment",
        "zymo", "tagment_cleanup", "gap_fill",
        "index_forward", "index_reverse", "ppc", "index_polymerase", "index_pcr",
        "final_beads", "final_cleanup", "cleaned_library", "allocate_final_qc", "quantified_library", "normalization",
        "other_normalized_libraries", "pool_libraries", "library",
        "allocate_hiseq_submission", "hiseq_aliquot", "pool_reserve",
        "hiseq2000", "submit_hiseq", "hiseq_submission",
    ]
    graph.declare_reviewed_scope(reviewed, source)
    graph.declare_reviewed_scope((
        "final_size_assay", "measure_final_size", "final_concentration_assay",
        "measure_final_concentration", "normalize_library",
    ), qc_source)
    graph.annotate(SourceDiscrepancy(
        "template_switch", "Two published TSO linkers",
        (SourceClaim("Picelli et al. 2013, Supplementary Tables 2 and 4",
                     "The selected TSO is the 23-nt handle + AC + rGrG+G."),
         SourceClaim("Picelli et al. 2014 Nature Protocols (doi:10.1038/nprot.2014.006), "
                     "Reagent Setup",
                     "The Smart-seq2 TSO is 5'-AAGCAGTGGTATCAACGCAGAGTACATrGrG+G-3'.")),
        "The drawn TSO uses ACAT.",
        ("The 2013 Online Methods print the oligo-dT and ISPCR primer but refer to a "
         "supplementary table for the TSO; the 2014 Nature Protocols Reagent Setup prints the "
         "longer form, which descendant protocols use. The 2013 article's pointer names "
         "Supplementary Table 1, while the TSO sequences are in Supplementary Table 2."),
        "The added AT is absent from the defining paper and is drawn inferred."))
    graph.annotate(SourceDiscrepancy(
        "index_pcr", "NPM reagent name in the paper and kit guide",
        (SourceClaim("Picelli et al. 2013, Online Methods, Tagmentation reaction and final PCR amplification",
                     "Lists 15 µl of Nextera PCR Primer Mix (NPM) and 5 µl of PCR Primer Cocktail (PPC)."),
         SourceClaim("Illumina Nextera DNA Library Prep Reference Guide 15027987 v01, p. 25",
                     "The contents of the same FC-121-1031 kit list Nextera PCR Master Mix (NPM) and PCR Primer Cocktail (PPC).")),
        "The schematic labels NPM as the PCR master mix and keeps PPC as a separate primer stock.",
        "The two sources use the same NPM and PPC abbreviations for distinct reagents in the same kit family.",
        "A later description of the same kit supports an inferred terminal PPC pair. "
        "The study-era stock composition remains open."))
    graph.annotate(Highlight(
        "index_pcr", "Kit identities and read plan",
        "The Online Methods use the Nextera DNA Sample Preparation kit (5 ng cDNA, 55 &deg;C "
        "5 min), a Zymo DNA Clean &amp; Concentrator-5 column, then enrichment PCR with "
        "NPM, N7xx, N5xx and PPC (72 &deg;C 3 min, 98 &deg;C 30 s, 5 cycles) and a 1:1 "
        "AMPure XP cleanup. Libraries were sequenced &ldquo;with Nextera dual indexes "
        "(i7+i5) on Illumina HiSeq 2000, giving 43bp reads after demultiplexing&rdquo;. "
        "Supplementary Table 5 costs a TruSeq Dual Index sequencing primer kit for Single "
        "Read runs, and all 76 GSE49321 runs (ENA PRJNA213629) are SINGLE-layout 43-base "
        "reads. This supports single-read acquisition with both indexes and no Read 2, "
        "but does not establish the acquired Read 1 cycle count. The contemporaneous "
        "Illumina insert 15029964 Rev C (2012) matches the source kit IDs and specifies "
        "8+8 standard index cycles. The vendor sequence letter dated 24 May 2012, page 3, "
        "prints those kit IDs, the adapter/index-primer orders and eight-base N5xx/N7xx "
        "members. These close the previous source-era order/width questions; individual "
        "study-well index assignments remain unassembled."))
    graph.annotate(Highlight(
        "tagment", "Selection after Tn5",
        "Heterologous s5/s7 fragments have both index-PCR sites. Same-end s5/s5 "
        "and s7/s7 candidate products are checked against the declared primer pair; "
        "their amplification and physical recovery fates remain unresolved."))
    return graph.require_publishable()

def preamp_template(insert_nt: int = 36, *, linker_inferred: bool = True) -> Construct:
    """Full-length cDNA before ISPCR.

    The ACAT linker is inferred when a descendant names Smart-seq2 without printing
    its TSO. Pass ``linker_inferred=False`` only when that source prints ACAT itself.
    """
    if insert_nt < 1:
        raise ValueError("SMART-seq2 cDNA insert must be non-empty")
    return Construct([
        Segment("5′ SMART handle", rt.SMART_HANDLE, "tso"),
        Segment("TSO linker", TSO_LINKER, inferred=linker_inferred),
        Segment("TSO G contribution", "GGG", "tso"),
        Segment("transcript cDNA", "X" * insert_nt, placeholder=True),
        Segment("poly(A) copy", "A" * DT_LEN),
        Segment("oligo-dT linker reverse complement", revcomp(DT_LINKER)),
        Segment("3′ SMART handle reverse complement", revcomp(rt.SMART_HANDLE), "tso"),
    ], name="SMART-seq2 full-length cDNA before ISPCR")


def ispcr_geometry(template: Construct | None = None) -> PCRGeometry:
    template = template or preamp_template()
    return PCRGeometry.symmetric(
        template, PCRPrimer("ISPCR", ISPCR),
        statement=("SMART-seq2 places the same 23-nt ISPCR handle at both cDNA ends, "
                   "so one primer species supplies both inward-facing sites."))


def nextera_index_geometry(final_library: Construct) -> PCRGeometry:
    """Invariant N5xx/N7xx landing sites; representative indices do not affect binding."""
    return PCRGeometry.exact(
        final_library,
        PCRPrimer("N5xx", nx.n5xx_primer("A" * 8), anneal_nt=len(nx.S5)),
        PCRPrimer("N7xx", nx.n7xx_primer("A" * 8), anneal_nt=len(nx.S7)),
        statement=("Nextera index primers terminate in s5 and s7; those 3′ regions face "
                   "inward on unlike-ended tagmented cDNA. Representative A8 index "
                   "windows show the invariant landing geometry."))


def ppc_geometry(indexed: Construct) -> PCRGeometry:
    """Conditional outer-primer contacts on indexed copies from the existing PCR."""
    return PCRGeometry.exact(
        indexed, PPC_P5, PPC_P7,
        statement="Inferred P5 and P7 terminal primers on copies made by N5xx and N7xx. "
                  "The composition of the 2013 stock remains unverified.",
    )


def oligo_section() -> OligoSection:
    """The page's oligos, assembled from this protocol's molecular constructors."""
    def seg(sequence: str, tag: str | None = None, **kw) -> Segment:
        return Segment("", sequence, tag, **kw)
    rows = [
        OligoEntry("oligo-dTVN", (seg(rt.SMART_HANDLE, "tso"), seg(DT_LINKER),
                                   seg("T" * DT_LEN, placeholder=True),
                                   seg(DT_ANCHOR, placeholder=True))),
        OligoEntry("Template Switching Oligo (TSO)",
                   (seg(rt.SMART_HANDLE, "tso"),
                    *[seg(s.top, s.tag, inferred=s.inferred) for s in defining_tso_linker()],
                    seg(rt.TSO_G_TAIL_LNA, placeholder=True))),
        OligoEntry("ISPCR primer", (seg(rt.SMART_HANDLE, "tso"),)),
        OligoEntry("Nextera mosaic end (ME)", (seg(nx.ME, "me"),)),
        OligoEntry("Nextera N/S5xx entry point (s5)", (seg(nx.S5, "s5"),)),
        OligoEntry("Nextera N7xx entry point (s7)", (seg(nx.S7, "s7"),)),
        OligoEntry("Nextera Index Kit N/S5xx index primer",
                   (seg(P5, "p5"), seg("[8-bp i5]", placeholder=True),
                    seg(nx.S5, "s5"))),
        OligoEntry("Nextera Index Kit N7xx index primer",
                   (seg(P7, "p7"), seg("[8-bp i7]", placeholder=True),
                    seg(nx.S7, "s7"))),
        OligoEntry("Inferred PPC i5 terminal primer",
                   (seg(PPC_P5.sequence, "p5", inferred=True),)),
        OligoEntry("Inferred PPC i7 terminal primer",
                   (seg(PPC_P7.sequence, "p7", inferred=True),)),
    ]
    return OligoSection(
        "Adapter and primer sequences", tuple(rows), multiline=True,
        note_html="""The oligo-dT primer, TSO and ISPCR primer share the same 23-nt
            handle. <code>rG</code> denotes RNA. <code>+G</code> denotes the SMART-seq2 LNA.""")


def final_section(graph: ProtocolGraph) -> str:
    con = graph.sequencing["hiseq_submission"].library
    duplex = Scene.duplex(con.segments)
    duplex.strands["top"].label = duplex.strands["bottom"].label = ""
    rows = duplex.rows() + annotation_rows(con, prefix_width=4)
    return ("<h3>Index PCR, AMPure cleanup and the final library</h3>\n"
            + panel(rows, cls="long")
            + info(f"{len(con)}&nbsp;bp excluding the insert; no UMI or cell barcode."))


def source_section() -> str:
    read = [
        "Picelli et al. 2013 Online Methods: reverse transcription, PCR preamplification, "
        "tagmentation and enrichment PCR conditions, oligo-dT30VN and ISPCR bases, read length",
        "Picelli et al. 2014 <i>Nature Protocols</i> Reagent Setup: the TSO, oligo-dT30VN and "
        "ISPCR bases of that version",
        "Picelli et al. 2013 Supplementary Tables 2 and 4: every TSO tested, and which one "
        "<i>Smart-seq2</i> uses (<code>rGrG+G</code>)",
        "Picelli et al. 2013 Supplementary Tables 1 and 3: per-library reaction variables",
        "Hagemann-Jensen et al. 2020 Supplementary Table 1, condition 1: the Nature "
        "Protocols Smart-seq2 oligo-dT, TSO and forward PCR primer, printed in full",
        "Hahaut et al. 2022 Supplementary Note 2: the same handle oligo-dT and the "
        "biotinylated ISPCR primer, attributed to Picelli et al. 2013",
        "Illumina adapter sequences (via <code>lib/nextera.py</code>) for the Nextera back end",
        "Fig. 1d and Example 1 give terminal and index primers for the same Nextera kit. "
        f'<a href="{PPC_SOURCE}">Dean et al., US20180127804A1</a>',
    ]
    return ('<details class="sources"><summary>Sources read for these bases</summary><ul>'
            + ''.join(f"<li>{item}</li>" for item in read)
            + '</ul></details>'
            + '<details class="sources"><summary>Related protocols</summary><ul>'
            + '<li><a href="https://doi.org/10.1038/nbt.2282">SMART-seq</a></li>'
            + '</ul></details>')


def render_page() -> str:
    from chemdraw import protocol_graph_panels

    graph = protocol_graph().require_publishable()
    plan = graph.sequencing["hiseq_submission"]
    return assemble_page(graph, (
        head("SMART-seq2 library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>SMART-seq2 — full-length single-cell mRNA</h1>',
        info(f'Defining source: <a href="https://doi.org/{DOI}">doi:{DOI}</a>.'),
        '<p class="research-notes"><a href="01_smart-seq2.html">Research notes</a></p>',
        '<p><a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From full-length cDNA to well-indexed fragments</h2>',
        info("Oligo(dT)-primed reverse transcription copies the RNA. Template switching "
             "installs the 5′ handle for preamplification. Tn5 fragments the cDNA and adds "
             "adapter entry points. Gap filling and index PCR produce the dual-indexed library."),
        info("The template-switch diagram uses the longer ACAT linker from the 2014 protocol. "
             "The defining 2013 tables give AC. The enrichment PCR diagram uses the "
             "kit guide’s Nextera PCR Master Mix meaning for NPM and keeps the separate PPC stock."),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("switched", "prepared_rt_input"),
            ("preamplified", "heated_switched_cdna"),
            ("tagmented", "cdna_for_tagmentation"),
            ("pcr_library", "tagmented_clean"),
        )),
        '<details><summary>TSO linker and NPM source discrepancies</summary>',
        AnnotationSlot.INTRO, '</details>',
        '<details><summary>Nextera workup and original read-plan sources</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '<details><summary>Inferred PPC contacts on indexed copies</summary>',
        info("The source added PPC to the same PCR mix as N5xx and N7xx. The "
             "inferred PPC terminal pair binds P5 and P7 after the index primers have copied "
             "those ends. The later example used independently ordered primers."),
        panel(ppc_geometry(plan.library).rows(), cls="long",
              caption="Inferred terminal PPC sites on the indexed PCR product"), '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        info("Read 1 reports cDNA. The original HiSeq 2000 data contain 43-base "
             "Read 1 records after demultiplexing. The i5/i7 pair identifies the "
             "source well. Acquired read and index cycle counts remain open."),
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles),
        final_section(graph),
        '<details><summary>Compatible Nextera sequencing primer sites</summary>',
        PrimerBindingSection("hiseq_submission", "Library sequencing",
                             "Sequencing primers: SMART-seq2", show_read_content=False),
        '</details></section>',
        '<details><summary>Adapter and primer orders</summary>', oligo_section(), '</details>',
        source_section(), '</div>',
    ))


def selftest() -> None:
    """Check exact source transcription and the inherited-linker boundary."""
    from checks import Check
    check = Check()
    check("Nature Protocols TSO, with ribo and LNA modifications", TSO,
          "AAGCAGTGGTATCAACGCAGAGTACATrGrG+G")
    check("Nature Protocols oligo-dT", OLIGO_DT,
          "AAGCAGTGGTATCAACGCAGAGTAC" + "T" * 30 + "VN")
    check("an inherited TSO linker is inferred by construction",
          preamp_template().get("TSO linker").inferred)
    check("a source-printed ACAT linker can be declared established",
          preamp_template(linker_inferred=False).get("TSO linker").inferred, False)
    graph = protocol_graph()
    tagged = graph.materials["tagmented"].state
    check("Column cleanup carries the same gapped duplex into gap fill",
          graph.materials["tagmented_clean"].state is tagged)
    rows = tagged.rows()
    check("The tagmented duplex has two rows with the free ME complements on their partner rows",
          [tuple(v.strand for v in row.visual) for row in rows if row.visual],
          [("top", "nt-bottom"), ("nt-top", "bottom")])
    check("Both recipient 3′ ends are nine bases short of the non-transferred strands",
          (tagged.strands["nt-bottom"].span("ME")[0] - tagged.strands["top"].span("core")[1],
           tagged.strands["bottom"].span("core'")[0] - tagged.strands["nt-top"].span("ME")[1]),
          (nx.TAGMENTATION_GAP, nx.TAGMENTATION_GAP))
    geometry = graph.steps["index_pcr"].geometry
    check("carried index stocks supply the exact N5xx and N7xx primer declarations",
          tuple(graph.materials[key].state.top() for key in
                ("index_forward_after_fill", "index_reverse_after_fill")),
          (geometry.forward.sequence, geometry.reverse.sequence))
    stock = graph.materials["ppc_after_fill"]
    check("the inferred PPC stock carries the two reported terminal oligos",
          (stock.inferred, tuple(primer.top() for primer in stock.state)),
          (True, ("AATGATACGGCGACCACCGA", "CAAGCAGAAGACGGCATACGA")))
    outer = ppc_geometry(final_library())
    check("PPC contacts face inward on copies after index incorporation",
          (outer.forward_hit.strand, outer.reverse_hit.strand), ("bottom", "top"))
    check.report()
