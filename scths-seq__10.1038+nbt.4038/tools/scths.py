"""Molecular construct model for scTHS-seq (Lake et al., 2018)."""
from __future__ import annotations

from dataclasses import replace

import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind)


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    return Segment(name=name, top=top, tag=tag, **kw)


T7_LEADER = "AATTAATACGACTCACTATA"
CONNECTOR = "GGGAGATCCACGCGC"
R5_EXAMPLE = "TCTAAT"
I5_OLIGO_INDEX = "CTCTCTAT"
I7_OLIGO_INDEX = "TCGCCTTA"
I7_INDEX_READ = "TAAGGCGA"


def r5_transposon() -> list[Segment]:
    return [seg("T7 leader/promoter", T7_LEADER, "t7"),
            seg("IVT/i5 connector", CONNECTOR, "t7"),
            seg("round-1 r5 barcode", "B" * 6, "cbc", placeholder=True),
            seg("s5", nx.S5, "s5"), seg("mosaic end", nx.ME, "me")]


def s7_transposon() -> list[Segment]:
    return [seg("s7", nx.S7, "s7"), seg("mosaic end", nx.ME, "me")]


def first_tagmented_scene(insert_nt: int = 28) -> Scene:
    """One end of a genomic fragment tagged by the T7/r5/s5 homodimer."""
    top = [*r5_transposon(), seg("accessible genomic DNA", "X" * insert_nt,
                                placeholder=True)]
    sc = Scene()
    sc.strand("top", top, label="round-1 tagged DNA")
    sc.anneal("ME bottom", [seg("mosaic end'", nx.ME_RC, "me")], to="top",
              pair=("mosaic end'", "mosaic end"), label="", mod5="p")
    sc.mark("top", "mosaic end", "9-nt genomic gap on the opposite strand")
    return sc


def ivt_template(insert_nt: int = 28) -> Construct:
    return Construct([seg("IVT/i5 connector", CONNECTOR, "t7"),
                      seg("round-1 r5 barcode", "B" * 6, "cbc", placeholder=True),
                      seg("s5", nx.S5, "s5"), seg("mosaic end", nx.ME, "me"),
                      seg("genomic DNA", "X" * insert_nt, placeholder=True)],
                     name="scTHS-seq re-made dsDNA")


def gap_filled_template(insert_nt: int = 28) -> Construct:
    return Construct([seg("T7 leader/promoter", T7_LEADER, "t7"),
                      *ivt_template(insert_nt)],
                     name="scTHS-seq promoter-bearing insertion end")


def ivt_population(template: Construct, *, before_cleanup: bool) -> Scene:
    coding = list(template)
    transcript = [
        replace(part, name="accessible genomic RNA" if part.name == "genomic DNA" else part.name,
                top=part.top.replace("T", "U"))
        for part in coding[1:]
    ]
    scene = Scene()
    scene.strand("released RNA", transcript, at=len(coding[0].top) if before_cleanup else 0,
                 label="Released RNA from the connector start")
    if before_cleanup:
        scene.strand("coding DNA", coding, label="Retained DNA coding strand")
        scene.anneal("template DNA", complement_segments(coding), to="coding DNA",
                     pair=("T7 leader/promoter'", "T7 leader/promoter"),
                     label="Retained DNA template strand")
    return scene


def second_tagmented_scene(insert_nt: int = 28) -> Scene:
    """Retained connector-bearing fragment with the opposite transferred s7 end."""
    retained = ivt_template(insert_nt - nx.TAGMENTATION_GAP)
    copied = complement_segments(list(retained))
    scene = Scene()
    scene.strand("retained strand", list(retained), label="connector-bearing strand with recessed 3′ end")
    scene.anneal("transferred s7 strand", [
        *s7_transposon(),
        seg("exposed genomic DNA across the gap", "X" * nx.TAGMENTATION_GAP, placeholder=True),
        *copied,
    ], to="retained strand", pair=("genomic DNA'", "genomic DNA"), label="s7-tagged opposite strand")
    scene.anneal("non-transfer strand", [seg("short ME complement", nx.ME_RC, "me")],
                 to="transferred s7 strand", pair=("short ME complement", "mosaic end"),
                 above=True, mod5="p", label="short transposon strand")
    return scene


def index_pcr_template(insert_nt: int = 28) -> Construct:
    return Construct([
        *ivt_template(insert_nt),
        seg("second mosaic end reverse complement", nx.ME_RC, "me"),
        seg("s7 reverse complement", nx.S7_RC, "s7"),
    ], name="scTHS-seq gap-filled connector-to-s7 template")


INDEX2_P5 = sp.custom(
    "Index 2 (i5)", "scTHS nXTv2 i5 index-read primer", il.P5,
    "Lake et al. 2018 Supplementary Table S12",
    "Reads i5, the 15-nt connector, the r5 barcode and three s5 bases.")
SEQ_PRIMERS = (sp.NEXTERA["R1"], sp.NEXTERA["I1"], INDEX2_P5)
RUN_ROLES = ("Read 1", "Index 1 (i7)", "Index 2 (i5)")


def final_library(insert_nt: int = 28) -> Construct:
    lib = Construct([
        seg("P5", il.P5, "p5"), seg("i5 index", I5_OLIGO_INDEX, "cbc",
                                        feature=feature("cell_i5", "cell_barcode", "combinatorial", group="cell_id", part="i5")),
        seg("IVT/i5 connector", CONNECTOR, "t7"),
        seg("round-1 r5 barcode", "B" * 6, "cbc", placeholder=True,
            feature=feature("cell_r5", "cell_barcode", "combinatorial", group="cell_id", part="round 1 r5")),
        seg("s5", nx.S5, "s5"), seg("mosaic end", nx.ME, "me"),
        seg("accessible genomic DNA", "X" * insert_nt, placeholder=True),
        seg("second mosaic end reverse complement", nx.ME_RC, "me"),
        seg("s7 reverse complement", nx.S7_RC, "s7"),
        seg("i7 index read", I7_INDEX_READ, "cbc",
            feature=feature("cell_i7", "cell_barcode", "combinatorial", group="cell_id", part="i7")),
        seg("P7 reverse complement", il.P7_RC, "p7"),
    ], name="scTHS-seq sequencing library")
    problems = sp.verify(lib, SEQ_PRIMERS, required_roles=RUN_ROLES)
    if problems:
        raise ValueError("invalid final scTHS-seq construct: " + "; ".join(problems))
    return lib


def final_scene() -> Scene:
    return Scene.duplex(list(final_library()), label="library")


def protocol_graph() -> ProtocolGraph:
    source = "Defining source: https://doi.org/10.1038/nbt.4038"
    graph = ProtocolGraph("scTHS-seq", authority=source)
    nuclei = graph.input("nuclei", "permeabilized nuclei in first-round wells",
                         MaterialKind.BIOLOGICAL, primary=True)
    r5_transposome = graph.input("r5_transposome", "barcoded T7/r5/s5 transposome",
                                 MaterialKind.ADAPTER)
    tn5 = graph.input("tn5", "Tn5 transposase", MaterialKind.CATALYST)
    first_tagged = graph.product("first_tagged", "round-1 r5-tagged accessible DNA",
                                 MaterialKind.MOLECULAR, state=first_tagmented_scene())
    first_waste = graph.product("first_tagmentation_waste",
                                "candidate non-library first-round tagmentation products",
                                MaterialKind.MOLECULAR)
    graph.react("first_tagmentation",
                "Tagment nuclei with a barcoded T7/r5/s5 homodimer",
                StepKind.TAGMENTATION,
                ((nuclei, InputRole.TEMPLATE), (r5_transposome, InputRole.STRUCTURAL),
                 (tn5, InputRole.CATALYST)), (first_tagged, first_waste))
    graph.mark_terminal(Terminal(first_waste.id, Disposition.UNRESOLVED, "Insertion classes and physical recovery remain unresolved; the source sorts tagged nuclei rather than these product classes."))
    sort_rule = graph.input("single_nucleus_sort", "sort 100 nuclei per second-round well",
                            MaterialKind.SELECTION)
    sorted_tagged = graph.product("sorted_tagged", "100-nucleus r5-tagged material per second-round well",
                                  MaterialKind.MOLECULAR)
    excluded = graph.product("sort_excluded", "excluded nuclei", MaterialKind.WASTE)
    graph.react("sort", "Sort 100 nuclei per second-round well", StepKind.SAMPLING,
                ((first_tagged, InputRole.TEMPLATE), (sort_rule, InputRole.SELECTION)),
                (sorted_tagged, excluded), changes_molecule=False)
    graph.discard(excluded, "events outside the single-nucleus gate are not processed")
    library_prep_source = "PMC5951394, Methods, scTHS-seq library preparation"
    fill_polymerase = graph.input("polymerase", "NEB Taq addition for first end fill-in",
                                  MaterialKind.CATALYST, source=library_prep_source)
    filled = graph.product("gap_filled", "gap-filled T7/r5 insertion templates",
                           MaterialKind.MOLECULAR, state=gap_filled_template())
    graph.react("gap_fill", "Fill transposase-generated gaps", StepKind.EXTENSION,
                ((sorted_tagged, InputRole.TEMPLATE), (fill_polymerase, InputRole.CATALYST)),
                (filled,), source=library_prep_source)
    t7 = graph.input("t7_polymerase", "T7 RNA polymerase", MaterialKind.CATALYST)
    ivt_rna = graph.product("ivt_rna", "T7-amplified insertion-end RNA",
                            MaterialKind.MOLECULAR, state=ivt_population(filled.state, before_cleanup=True))
    graph.react("ivt", "Transcribe each insertion end from its T7 promoter",
                StepKind.TRANSCRIPTION,
                ((filled, InputRole.TEMPLATE), (t7, InputRole.CATALYST)), (ivt_rna,))
    ivt_cleanup = graph.input("ivt_cleanup_reagent", "Post-IVT SPRI binding and washes", MaterialKind.SELECTION)
    recovered_rna = graph.product("recovered_ivt_rna", "Recovered insertion-end RNA for reverse transcription",
                                  MaterialKind.MOLECULAR, state=ivt_population(filled.state, before_cleanup=False))
    ivt_wash = graph.product("ivt_wash", "Excluded supernatant and washes", MaterialKind.WASTE)
    graph.react("recover_ivt_rna", "Recover amplified RNA before random priming", StepKind.CLEANUP,
                ((ivt_rna, InputRole.TEMPLATE), (ivt_cleanup, InputRole.SELECTION)),
                (recovered_rna, ivt_wash))
    graph.discard(ivt_wash, "Excluded wash fractions; residual DNA partition remains unassigned.")
    random_primer = graph.input("random_rt_primer", "random reverse-transcription primer",
                                MaterialKind.OLIGO)
    rt = graph.input("reverse_transcriptase", "reverse transcriptase", MaterialKind.CATALYST)
    cdna = graph.product("cdna", "random-primed insertion-end cDNA", MaterialKind.MOLECULAR)
    graph.react("reverse_transcription", "Random-prime the amplified RNA",
                StepKind.REVERSE_TRANSCRIPTION,
                ((recovered_rna, InputRole.TEMPLATE), (random_primer, InputRole.STRUCTURAL),
                 (rt, InputRole.CATALYST)), (cdna,))
    rnase_h = graph.input("rnase_h", "RNase H", MaterialKind.CATALYST)
    rna_depleted = graph.product("rna_depleted", "cDNA after RNA-hybrid digestion", MaterialKind.MOLECULAR)
    graph.react("digest_hybrid_rna", "Digest hybrid RNA before second-strand synthesis", StepKind.DIGESTION,
                ((cdna, InputRole.TEMPLATE), (rnase_h, InputRole.CATALYST)), (rna_depleted,))
    connector_primer = graph.input("connector_primer", "IVT-connector dsDNA primer",
                                   MaterialKind.OLIGO)
    second_strand_polymerase = graph.input(
        "second_strand_polymerase", "Separate NEB Taq addition for second-strand synthesis",
        MaterialKind.CATALYST, source=library_prep_source)
    remade = graph.product("remade_dsdna", "connector-primed re-made dsDNA",
                           MaterialKind.MOLECULAR, state=ivt_template())
    graph.react("dsdna_conversion", "Make dsDNA from the IVT connector",
                StepKind.EXTENSION,
                ((rna_depleted, InputRole.TEMPLATE), (connector_primer, InputRole.STRUCTURAL),
                 (second_strand_polymerase, InputRole.CATALYST)), (remade,), source=library_prep_source)
    s7_transposome = graph.input("s7_transposome", "s7-only second transposome",
                                 MaterialKind.ADAPTER)
    second_tagged = graph.product("second_tagged", "r5-to-s7 doubly tagged fragments",
                                  MaterialKind.MOLECULAR, state=second_tagmented_scene())
    second_waste = graph.product("second_tagmentation_waste",
                                 "non-library second-round products", MaterialKind.WASTE)
    graph.react("second_tagmentation", "Tagment the re-made dsDNA with s7-only Tn5",
                StepKind.TAGMENTATION,
                ((remade, InputRole.TEMPLATE), (s7_transposome, InputRole.STRUCTURAL),
                 (tn5, InputRole.CATALYST)), (second_tagged, second_waste))
    graph.mark_terminal(Terminal(
        second_waste.id, Disposition.UNRESOLVED,
        "Fragments without an r5-to-s7 configuration lack the intended amplification path. "
        "The source does not assign their physical fate at this tagmentation."))
    stop = graph.input("second_tagmentation_stop", "Guanidine hydrochloride", MaterialKind.CONDITION)
    stopped = graph.product("second_tagmentation_stopped", "Stopped second tagmentation preparation",
                            MaterialKind.MOLECULAR, state=second_tagged.state)
    graph.react("stop_second_tagmentation", "Stop the second tagmentation with guanidine",
                StepKind.QUENCHING, ((second_tagged, InputRole.TEMPLATE), (stop, InputRole.CONDITION)),
                (stopped,), changes_molecule=False)
    beads = graph.input("second_tagmentation_beads", "2× SPRI cleanup", MaterialKind.SELECTION)
    eluate = graph.product("second_tagmentation_eluate", "Recovered DNA transferred to the qPCR plate",
                           MaterialKind.MOLECULAR, state=stopped.state)
    residue = graph.product("second_tagmentation_residue", "Excluded SPRI fractions", MaterialKind.WASTE)
    graph.react("recover_second_tagmentation", "Purify stopped products and transfer the eluate for qPCR",
                StepKind.CLEANUP, ((stopped, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (eluate, residue), changes_molecule=False)
    graph.discard(residue, "Excluded by the published bead cleanup.")
    graph.declare_reviewed_scope(("second_tagmentation_stop", "stop_second_tagmentation",
                                  "second_tagmentation_beads", "recover_second_tagmentation"), source)
    pcr_polymerase = graph.input("pcr_polymerase", "KAPA SYBR Fast qPCR polymerase", MaterialKind.CATALYST)
    template = index_pcr_template()
    filled_second = graph.product("second_gap_filled", template.name, MaterialKind.MOLECULAR, state=template)
    forward = PCRPrimer("scT7_S502", il.P5 + I5_OLIGO_INDEX + CONNECTOR, len(CONNECTOR))
    reverse = PCRPrimer("N701", nx.n7xx_primer(I7_OLIGO_INDEX), len(nx.S7))
    p5 = graph.input("p5_primer", "scT7 S502 i5/P5 primer", MaterialKind.OLIGO,
                     state=Construct([seg(forward.name, forward.sequence)]))
    p7 = graph.input("p7_primer", "N701 i7/P7 primer", MaterialKind.OLIGO,
                     state=Construct([seg(reverse.name, reverse.sequence)]))
    primers_and_mix = ((p5, InputRole.STRUCTURAL), (p7, InputRole.STRUCTURAL),
                       (pcr_polymerase, InputRole.CATALYST))
    graph.react("second_gap_fill", "Fill the second transposition gap at the qPCR opening hold",
                StepKind.EXTENSION, ((eluate, InputRole.TEMPLATE), *primers_and_mix),
                (filled_second,))
    final = final_library()
    library = graph.product("library", final.name, MaterialKind.LIBRARY, state=final)
    graph.react("library_pcr", "Add i5/P5 and i7/P7: typically 9–12 qPCR cycles",
                StepKind.PCR,
                ((filled_second, InputRole.TEMPLATE), *primers_and_mix), (library,),
                geometry=PCRGeometry.exact(
                    template, forward, reverse,
                    statement="Table S12 prints scT7_S502 and N701. Their 3′ ends pair at the "
                              "15-base IVT connector and 15-base s7 site after the opening hold."))
    finishing_source = source + " (scTHS-seq library validation, pooling and sequencing)"
    gel_sample = graph.product("validation_gel_sample", "1 µL qPCR product for validation gel",
                               MaterialKind.MOLECULAR)
    well_stock = graph.product("validated_well_stock", "Indexed PCR stock retained for pooling",
                               MaterialKind.LIBRARY, state=final)
    graph.react("allocate_validation", "Reserve a qPCR aliquot for gel validation", StepKind.SPLIT,
                ((library, InputRole.TEMPLATE),), (gel_sample, well_stock),
                changes_molecule=False, source=finishing_source)
    gel = graph.input("validation_gel", "SYBR Gold-stained TBE validation gel",
                      MaterialKind.CONDITION, source=finishing_source)
    measured = graph.product("validation_gel_measured", "Assayed qPCR validation material",
                             MaterialKind.QC)
    yield_result = graph.product("pooling_yield_result", "Yield assessment informing pooling volume",
                                 MaterialKind.CONDITION, inferred=True)
    graph.react("observe_validation_gel", "Assess the separate validation sample",
                StepKind.GENERIC, ((gel_sample, InputRole.ANALYTE), (gel, InputRole.CONDITION)),
                (measured, yield_result), changes_molecule=False, source=finishing_source)
    graph.mark_terminal(Terminal(measured.id, Disposition.QC, "Gel material stays outside the pool."))
    contribution = graph.product("well_pool_contribution", "Selected aliquot from the retained well",
                                 MaterialKind.LIBRARY, state=final)
    remainder = graph.product("well_pool_remainder", "Remaining indexed well stock",
                              MaterialKind.MOLECULAR, state=final)
    graph.react("allocate_pool_contribution",
                "Select 2 µL, or 4–6 µL for a low-yield well", StepKind.SAMPLING,
                ((well_stock, InputRole.TEMPLATE), (yield_result, InputRole.CONDITION)),
                (contribution, remainder), changes_molecule=False, source=finishing_source)
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED, "Fate of unused stock is unassigned."))
    peers = graph.input("other_indexed_wells", "Aliquots of other uniquely indexed qPCR reactions",
                        MaterialKind.LIBRARY)
    pooled = graph.product("pooled_qpcr_library", "Pool of indexed qPCR reactions",
                           MaterialKind.LIBRARY, state=final)
    graph.react("pool_indexed_reactions", "Pool uniquely indexed qPCR aliquots", StepKind.POOL,
                ((contribution, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)),
                (pooled,), changes_molecule=False)
    size_source = ("Sos et al. 2016, THS-seq Methods, PMID 26846207, gel size selection; "
                   "cited by the scTHS-seq pooling Methods.")
    selector = graph.input("pool_size_selection", "Gel size selection, approximately 220–1,000 bp",
                           MaterialKind.SELECTION, source=size_source)
    selected = graph.product("size_selected_pool", "Size-selected indexed pool",
                             MaterialKind.LIBRARY, state=final)
    excluded = graph.product("size_excluded_pool", "Material outside the retained size fraction",
                             MaterialKind.MOLECULAR)
    graph.react("select_pool_sizes", "Size-select the indexed pool", StepKind.SELECTION,
                ((pooled, InputRole.TEMPLATE), (selector, InputRole.SELECTION)),
                (selected, excluded), changes_molecule=False, source=size_source)
    graph.mark_terminal(Terminal(excluded.id, Disposition.UNRESOLVED, "Fate of excluded material is unspecified here."))
    qubit = graph.product("qubit_sample", "Pooled library aliquot for Qubit", MaterialKind.QC)
    retained = graph.product("sequencing_pool", "Size-selected pool retained after quantification",
                             MaterialKind.LIBRARY, state=final)
    graph.react("allocate_pool_qc", "Reserve pool material for Qubit quantification", StepKind.SPLIT,
                ((selected, InputRole.TEMPLATE),), (qubit, retained), changes_molecule=False)
    graph.mark_terminal(Terminal(qubit.id, Disposition.QC, "Used for Qubit quantification."))
    graph.declare_reviewed_scope(("allocate_validation", gel.id, "observe_validation_gel", "allocate_pool_contribution",
                                  peers.id, "pool_indexed_reactions",
                                  selector.id, "select_pool_sizes", "allocate_pool_qc", retained.id),
                                 finishing_source)
    graph.sequence(retained, SequencingPlan(
        library=final, primers=SEQ_PRIMERS, acquired_roles=RUN_ROLES,
        read_lengths={"Read 1": 50, "Index 1 (i7)": 8, "Index 2 (i5)": 32},
        read_uses={"Read 1": "include", "Index 1 (i7)": "extract_and_demultiplex",
                   "Index 2 (i5)": "extract_and_demultiplex"}))
    graph.declare_reviewed_scope(("rnase_h", "digest_hybrid_rna",
        "nuclei", "r5_transposome", "tn5", "first_tagmentation",
        "single_nucleus_sort", "sort", "polymerase", "gap_fill", "t7_polymerase",
        "ivt", "ivt_cleanup_reagent", "recover_ivt_rna",
        "random_rt_primer", "reverse_transcriptase", "reverse_transcription",
        "connector_primer", "dsdna_conversion", "s7_transposome",
        "second_tagmentation", "second_strand_polymerase", "pcr_polymerase", "second_gap_fill",
        "p5_primer", "p7_primer", "library_pcr", "library"),
        source)
    return graph.require_publishable()
