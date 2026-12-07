"""mcSCRB-seq reaction graph, owned by its defining protocol."""
from __future__ import annotations
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1] / "scrb-seq__10.1101+003236" / "tools"), str(HERE.parents[1] / "lib")]
import scrb as S
import illumina as il
import nextera as nx
from chemdraw import Construct, Scene, Segment, complement_segments
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind, Terminal)
from protocol_model import role
from scrb_graph import rt_scenes, tagmented_enrichment_scene

SOURCE_OLIGO_EXCEPTIONS = {
    "transposome": (
        "The mcSCRB-seq source names the s7-loaded Nextera transposome but does not "
        "print its complete loaded-end sequence. This state is assembled from the "
        "shared Nextera s7 and mosaic-end constants, not transcribed as one oligo."
    ),
}


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    return Segment(name=name, top=top, tag=tag, **kw)


def protocol_graph() -> ProtocolGraph:
    protocol = S.MCSCRB
    source = "https://doi.org/10.1038/s41467-018-05347-6"
    graph = ProtocolGraph(protocol, authority=source)
    prime, switch_contact = rt_scenes(protocol)
    mrna = graph.input("mrna", "polyadenylated RNA from one well",
                       MaterialKind.BIOLOGICAL, state=prime, primary=True)
    oligo_dt = graph.input("barcoded_oligo_dt", "barcoded oligo-dT E3V6NEXT",
                           MaterialKind.OLIGO,
                           state=S.FULL_HANDLE + "N" * (S.BARCODE_LEN + S.UMI_LEN)
                                 + "T" * S.DT_LEN + "VN",
                           source=source + "; E3V6NEXT in Supplementary Methods")
    reverse_transcriptase = graph.input("reverse_transcriptase",
                                       "Maxima H-minus reverse transcriptase",
                                       MaterialKind.CATALYST)
    crowding = graph.input("crowding", "7.5% final PEG8000", MaterialKind.CONDITION)
    first_parts = [*S.oligo_dt_segments(), *switch_contact.strands["first-strand cDNA"].segs[-2:]]
    first_state = Scene()
    first_state.strand("first-strand cDNA", first_parts)
    first_state.strand("RNA templates", [role("Possible source RNA or RNA–cDNA hybrids")],
                       label="No RNA digestion is assigned during reverse transcription")
    first = graph.product("first_strand", "barcoded first-strand cDNA",
                          MaterialKind.MOLECULAR, state=first_state)
    graph.react("reverse_transcription",
                "Reverse-transcribe from the barcoded oligo-dT primer",
                StepKind.REVERSE_TRANSCRIPTION,
                ((mrna, InputRole.TEMPLATE),
                 (oligo_dt, InputRole.STRUCTURAL),
                 (reverse_transcriptase, InputRole.CATALYST), (crowding, InputRole.CONDITION)), (first,))
    tso = graph.input("tso", "E5V6NEXT template-switching oligo",
                      MaterialKind.OLIGO, state=Construct(S.tso_segments(protocol)))
    switched_state = Scene()
    switched_state.strand("RNA templates", first.state.strands["RNA templates"].segs,
                          label="Possible original RNA; not consumed by template switching")
    switched_state.strand("switched cDNA", [*first.state.strands["first-strand cDNA"].segs,
                                            *complement_segments(tso.state.segments[:-1])])
    switched_strand = Construct(switched_state.strands["switched cDNA"].segs,
                                name="Representative switched mcSCRB cDNA")
    switched = graph.product("template_switched_cdna",
                             "template-switched barcoded cDNA",
                             MaterialKind.MOLECULAR, state=switched_state, chemical_state=switched_strand)
    graph.react("template_switch", "Install the opposite preamplification handle",
                StepKind.TEMPLATE_SWITCHING,
                ((first, InputRole.TEMPLATE), (tso, InputRole.STRUCTURAL),
                 (reverse_transcriptase, InputRole.CATALYST)), (switched,))

    peers = graph.input("peer_wells", "barcoded cDNA from the other wells",
                        MaterialKind.MOLECULAR, state=switched_state)
    pooled = graph.product("pooled_cdna", "pooled barcoded cDNA",
                           MaterialKind.MOLECULAR, state=switched.state, chemical_state=switched.chemical_state)
    graph.react("pool", "Pool wells after cell-barcode installation", StepKind.POOL,
                ((switched, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)),
                (pooled,), changes_molecule=False)
    spri = graph.input("postpool_spri", "SPRI cleanup beads", MaterialKind.SELECTION)
    spri_clean = graph.product("postpool_clean", "SPRI-purified pooled cDNA", MaterialKind.MOLECULAR, state=pooled.state, chemical_state=pooled.chemical_state)
    spri_waste = graph.product("postpool_waste", "unretained material from pooled cDNA cleanup", MaterialKind.WASTE)
    graph.react("postpool_cleanup", "SPRI-purify pooled cDNA before Exonuclease I", StepKind.CLEANUP,
                ((pooled, InputRole.TEMPLATE), (spri, InputRole.SELECTION)), (spri_clean, spri_waste), changes_molecule=False)
    graph.discard(spri_waste, "removed by pooled cDNA bead cleanup")
    exonuclease = graph.input("exonuclease_i", "exonuclease I",
                              MaterialKind.CATALYST)
    cleaned = graph.product("cleaned_cdna", "Pooled cDNA and co-carried primer digestion products",
                            MaterialKind.MOLECULAR, state=spri_clean.state, chemical_state=spri_clean.chemical_state)
    graph.react("remove_unused_primers", "Remove unused primers with exonuclease I",
                StepKind.DIGESTION,
                ((spri_clean, InputRole.TEMPLATE),
                 (exonuclease, InputRole.CATALYST)), (cleaned,))

    heat_source = source + "; Methods, cDNA synthesis (PMC6062574, JATS line 143)"
    hot_step = graph.input("exoi_heat", "Post-exonuclease heat inactivation",
                           MaterialKind.CONDITION, source=heat_source)
    heat_inactivated = graph.product("heat_inactivated_cdna", "cDNA preparation after Exonuclease I heat inactivation",
                                     MaterialKind.MOLECULAR, state=tuple(cleaned.state.rows()),
                                     chemical_state=cleaned.chemical_state)
    graph.react("inactivate_exoi", "Heat-inactivate Exonuclease I in the retained preparation",
                StepKind.THERMAL_TREATMENT,
                ((cleaned, InputRole.TEMPLATE), (hot_step, InputRole.CONDITION)),
                (heat_inactivated,), changes_molecule=False, source=heat_source)
    graph.declare_reviewed_scope((hot_step.id, "inactivate_exoi", heat_inactivated.id), heat_source)

    preamp_primer = PCRPrimer("SINGV6", S.PCR_HANDLE)
    preamp_source = source + "; cDNA synthesis Methods and Supplementary Methods, SINGV6"
    preamp_stock = graph.input("preamp_master_mix", "Study Terra direct PCR master mix",
                               MaterialKind.MOLECULAR, source=preamp_source)
    preamp_oligo = graph.product("preamp_primer", "SINGV6 preamplification primer",
                                 MaterialKind.OLIGO,
                                 state=Construct([seg("SINGV6", S.PCR_HANDLE)]), source=preamp_source)
    preamp_polymerase = graph.product("preamp_polymerase", "Terra direct polymerase",
                                      MaterialKind.CATALYST, source=preamp_source)
    first_copy = PrimerExtension(heat_inactivated.chemical_state, preamp_oligo.state, len(S.PCR_HANDLE),
                                 "The first SINGV6 copy starts on the copied template-switch handle.")
    copied_state = first_copy.product("Representative first SINGV6 copy")
    copied = graph.product("preamp_first_copy", copied_state.name, MaterialKind.MOLECULAR,
                           state=copied_state, chemical_state=copied_state)
    preamp_buffer = graph.product("preamp_buffer", "Terra direct buffer in the one PCR premix",
                                   MaterialKind.CONDITION, source=preamp_source)
    graph.react("preamp_inventory", "Identify the components of the study preamplification mix",
                StepKind.GENERIC, ((preamp_stock, InputRole.TEMPLATE),),
                (preamp_oligo, preamp_polymerase, preamp_buffer),
                changes_molecule=False, source=preamp_source)
    mix_components = ((preamp_oligo, InputRole.STRUCTURAL),
                      (preamp_polymerase, InputRole.CATALYST),
                      (preamp_buffer, InputRole.CONDITION))
    continued_mix = tuple(
        (graph.product("carried_" + component.id, component.label + " retained after the first copy",
                       component.kind, state=component.state, source=preamp_source), role)
        for component, role in mix_components)
    graph.react("make_preamp_first_copy", "INFERRED within preamplification — copy the recovered first strand",
                StepKind.EXTENSION, ((heat_inactivated, InputRole.TEMPLATE), *mix_components),
                (copied, *(component for component, _ in continued_mix)),
                geometry=first_copy, source=preamp_source)
    graph.declare_reviewed_scope(("make_preamp_first_copy", "preamp_inventory", preamp_stock.id),
                                 preamp_source)
    preamp_state = S.preamp_product()
    amplified = graph.product("amplified_cdna", "amplified full-length cDNA",
                              MaterialKind.MOLECULAR, state=preamp_state)
    graph.react("preamp", "Preamplify full-length cDNA with SINGV6: 15 cycles",
                StepKind.PCR,
                ((copied, InputRole.TEMPLATE), *continued_mix), (amplified,),
                geometry=PCRGeometry.symmetric(
                    copied_state, preamp_primer,
                    statement="SINGV6 binds the shared handle at both cDNA ends."))

    input_scope = source + "; Methods, Library preparation (PMC6062574 JATS line 149)"
    preamp_beads = graph.input("preamp_cleanup_beads", "SPRI beads at 0.8 volumes",
                               MaterialKind.SELECTION, source=input_scope)
    purified = graph.product("purified_preamp", "Purified full-length cDNA in the 10 µL eluate",
                             MaterialKind.MOLECULAR, state=preamp_state)
    cleanup_waste = graph.product("preamp_cleanup_waste", "Removed SPRI cleanup fractions",
                                  MaterialKind.WASTE)
    graph.react("purify_preamp", "SPRI-purify the preamplified cDNA", StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (preamp_beads, InputRole.SELECTION)),
                (purified, cleanup_waste), source=input_scope)
    graph.discard(cleanup_waste, "Excluded during preamplification-product cleanup.")
    picogreen = graph.product("preamp_picogreen", "Analytical PicoGreen quantification aliquot",
                              MaterialKind.QC, state=purified.state)
    bioanalyzer = graph.product("preamp_bioanalyzer", "Analytical Bioanalyzer sizing aliquot",
                                MaterialKind.QC, state=purified.state)
    measured = graph.product("measured_preamp", "Retained cDNA from a sample that passes both checks",
                             MaterialKind.MOLECULAR, state=purified.state)
    graph.react("allocate_preamp_qc", "Reserve separate cDNA samples for concentration and sizing",
                StepKind.SPLIT, ((purified, InputRole.TEMPLATE),), (picogreen, bioanalyzer, measured),
                changes_molecule=False, source=input_scope)
    measured_conditions = []
    for key, aliquot, assay_label, measurement in (
        ("picogreen", picogreen, "Quant-iT PicoGreen dsDNA Assay Kit", "cDNA mass concentration"),
        ("bioanalyzer", bioanalyzer, "Agilent High Sensitivity DNA chip", "cDNA fragment distribution"),
    ):
        assay = graph.input(key + "_assay", assay_label, MaterialKind.CONDITION, source=input_scope)
        result = graph.product(key + "_measurement", measurement, MaterialKind.CONDITION)
        spent = graph.product(key + "_measured_sample", "Analytical material after measurement",
                              MaterialKind.QC)
        graph.react(key + "_measure", "Measure " + measurement, StepKind.GENERIC,
                    ((aliquot, InputRole.TEMPLATE), (assay, InputRole.CONDITION)), (spent, result),
                    changes_molecule=False, source=input_scope)
        graph.mark_terminal(Terminal(spent.id, Disposition.QC, "Independent analytical material."))
        graph.declare_reviewed_scope((assay.id, key + "_measure"), input_scope)
        measured_conditions.append((result, InputRole.CONDITION))
    selected_input = graph.product("nextera_input", "Selected 0.8 ng amplified cDNA",
                                   MaterialKind.MOLECULAR, state=measured.state)
    rest = graph.product("preamp_remaining_stock", "Untransferred amplified cDNA, if present",
                         MaterialKind.MOLECULAR, state=measured.state)
    graph.react("allocate_nextera_cdna", "Select the reported cDNA input for Nextera XT",
                StepKind.SPLIT, ((measured, InputRole.TEMPLATE), *measured_conditions),
                (selected_input, rest),
                changes_molecule=False, source=input_scope)
    graph.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED,
                                 "Untransferred amount and fate remain open."))
    graph.declare_reviewed_scope(("preamp_cleanup_beads", "purify_preamp", "allocate_preamp_qc",
                                  "allocate_nextera_cdna"), input_scope)

    transposome = graph.input("transposome", "s7-loaded Nextera transposome",
                              MaterialKind.ADAPTER,
                              state=Construct([seg("s7", nx.S7, "s7"),
                                               seg("ME", nx.ME, "me")]))
    tn5 = graph.input("tn5", "Tn5 transposase", MaterialKind.CATALYST)
    # The mcSCRB v1 guide explicitly uses Nextera XT with the same retained
    # capture-side and s7 index-primer architecture. Reuse only the local end.
    template = S.enrichment_template()
    tagmented = graph.product(
        "tagmented_capture_fragment", "Tagmentation mixture containing oligo-dT/s7 products",
        MaterialKind.MOLECULAR, state=tagmented_enrichment_scene(template))
    graph.react("tagment", "Tagment amplified full-length cDNA",
                StepKind.TAGMENTATION,
                ((selected_input, InputRole.TEMPLATE),
                 (transposome, InputRole.STRUCTURAL),
                 (tn5, InputRole.CATALYST)),
                (tagmented,))
    stop_source = "Paper-linked mcSCRB-seq author protocol, steps 39–40"
    stop_buffer = graph.input("tagment_stop_buffer", "Nextera XT NT Buffer",
                              MaterialKind.CONDITION, source=stop_source)
    stopped = graph.product("stopped_tagmentation", "Neutralized tagmentation mixture",
                            MaterialKind.MOLECULAR, state=tagmented.state)
    graph.react("stop_tagmentation", "Neutralize tagmentation before enrichment PCR",
                StepKind.GENERIC, ((tagmented, InputRole.TEMPLATE),
                                   (stop_buffer, InputRole.CONDITION)),
                (stopped,), changes_molecule=False, source=stop_source)
    graph.declare_reviewed_scope(("tagment_stop_buffer", "stop_tagmentation"), stop_source)

    p5_primer = PCRPrimer("P5NEXTPT5", S.P5_ENRICH, anneal_nt=len(S.FULL_HANDLE))
    n7_sequence = il.P7 + "N" * 8 + nx.S7
    n7_primer = PCRPrimer("N7xx", n7_sequence, anneal_nt=len(nx.S7))
    p5 = graph.input("p5_enrichment_primer", "P5NEXTPT5 enrichment primer, terminal phosphorothioate bonds",
                     MaterialKind.OLIGO,
                     state=Construct([seg("P5NEXTPT5", S.P5_ENRICH)]))
    n7 = graph.input("n7_index_primer", "N7xx indexed enrichment primer",
                     MaterialKind.OLIGO,
                     state=Construct([seg("N7xx", n7_sequence, placeholder=True)]))
    library_polymerase = graph.input("library_polymerase", "library-PCR polymerase",
                                     MaterialKind.CATALYST)
    enrichment_template = graph.product(
        "enrichment_template", "PCR mixture containing gap-filled oligo-dT/s7 precursors",
        MaterialKind.MOLECULAR, state=template)
    graph.react("index_gap_fill", "Fill the recessed strand at the Nextera opening hold",
                StepKind.EXTENSION,
                ((stopped, InputRole.TEMPLATE), (library_polymerase, InputRole.CATALYST)),
                (enrichment_template,))
    final = S.final_library(protocol)
    library = graph.product("library", f"{protocol} sequencing library",
                            MaterialKind.LIBRARY, state=final)
    graph.react("enrichment_pcr", "Select the 3′ cDNA end and add P5, P7 and i7",
                StepKind.PCR,
                ((enrichment_template, InputRole.TEMPLATE),
                 (p5, InputRole.STRUCTURAL), (n7, InputRole.STRUCTURAL),
                 (library_polymerase, InputRole.CATALYST)), (library,),
                geometry=PCRGeometry.exact(
                    template, p5_primer, n7_primer,
                    statement="The paper-linked v1 guide prints P5NEXTPT5 and the N7xx family. "
                              "After the opening gap fill, their 3′ ends pair to the Read 1 handle and s7."))
    recovery_source = "Published Methods, cDNA amplification and Nextera library preparation"
    peers = graph.input("other_indexed_libraries", "Other indexed libraries selected for the same pool",
                        MaterialKind.MOLECULAR, source=recovery_source)
    pool = graph.product("indexed_library_pool", "Pooled indexed libraries before size selection",
                         MaterialKind.MOLECULAR, state=library.state)
    graph.react("pool_indexed_libraries", "Pool indexed libraries before gel selection", StepKind.POOL,
                ((library, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)), (pool,),
                source=recovery_source, changes_molecule=False)
    gel = graph.input("size_selection_gel", "2% E-Gel Agarose EX", MaterialKind.SELECTION)
    selected = graph.product("gel_selected_library", "Excised 300–800 bp library fraction",
                             MaterialKind.MOLECULAR, state=pool.state)
    off_size = graph.product("gel_excluded", "Material outside the excised interval", MaterialKind.WASTE)
    graph.react("select_gel_interval", "Excise the selected library interval", StepKind.SELECTION,
                ((pool, InputRole.TEMPLATE), (gel, InputRole.SELECTION)), (selected, off_size),
                source=recovery_source, changes_molecule=False)
    graph.discard(off_size, "Excluded by the gel cut.")
    column = graph.input("gel_recovery_column", "Qiagen MinElute gel extraction kit",
                         MaterialKind.SELECTION)
    recovered = graph.product("recovered_library", "Recovered size-selected library for sequencing",
                              MaterialKind.LIBRARY, state=selected.state)
    residue = graph.product("gel_recovery_waste", "Removed gel and column fractions", MaterialKind.WASTE)
    graph.react("recover_gel_library", "Recover the selected DNA with MinElute", StepKind.CLEANUP,
                ((selected, InputRole.TEMPLATE), (column, InputRole.SELECTION)), (recovered, residue),
                source=recovery_source, changes_molecule=False)
    graph.discard(residue, "Excluded during column recovery.")
    graph.declare_reviewed_scope((peers.id, "pool_indexed_libraries", gel.id, "select_gel_interval",
                                  column.id, "recover_gel_library", recovered.id), recovery_source)
    lengths = {"Read 1": 16, "Index 1 (i7)": 8, "Read 2": 50}
    graph.sequence(recovered, SequencingPlan(
        library=final, primers=S.READ_PRIMERS,
        acquired_roles=tuple(p.role for p in S.READ_PRIMERS),
        read_lengths=lengths, limitation="Main Methods specify16-base R1 and50-base R2; the8-base i7 read is acquired when multiplexing libraries, not an unconditional read of every experiment."))
    reviewed = [
        "crowding", "postpool_spri", "postpool_cleanup", "mrna", "barcoded_oligo_dt", "reverse_transcriptase",
        "reverse_transcription", "tso", "template_switch", "peer_wells", "pool",
        "exonuclease_i", "remove_unused_primers", "preamp_primer",
        "preamp_polymerase", "preamp", "transposome", "tn5", "tagment",
        "p5_enrichment_primer", "n7_index_primer", "library_polymerase",
        "enrichment_pcr", "library",
    ]
    graph.declare_reviewed_scope(reviewed, source)
    graph.declare_reviewed_scope(("index_gap_fill",), "mcSCRB-seq protocol v1, step 42, https://doi.org/10.17504/protocols.io.nrkdd4w")
    graph.annotate(SourceDiscrepancy(
        "library", "Published size-selection ranges differ",
        (SourceClaim("Bagnoli et al. 2018, Library preparation", "300–800 bp"),
         SourceClaim("Paper-linked protocols.io v1, step 51", "300–900 bp")),
        "The schematic shows library chemistry through amplification and leaves size selection outside that view.",
        "The main article and the protocol revision it cites print these different upper bounds.",
        "The choice of size range in individual runs is unassigned."))
    return graph.require_publishable()
