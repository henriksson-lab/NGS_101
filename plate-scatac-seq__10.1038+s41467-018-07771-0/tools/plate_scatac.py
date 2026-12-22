"""Molecular construct model for Plate_scATAC-seq (Chen et al., 2018)."""
from __future__ import annotations
import illumina as il
from tagmentation import compact_gapped_duplex
import nextera as nx
import seqprimers as sp
from chemdraw import Construct,Scene,Segment,complement_segments,feature,revcomp
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (Disposition, Terminal, AnnotationSlot, InputRole, MaterialKind, MolecularRelation, ProtocolGraph,
                            SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind)

def seg(name,top,tag=None,**kw): return Segment(name=name,top=top,tag=tag,**kw)

I7_N701="TCGCCTTA"; I5_S502="CTCTCTAT"
WELL_I5 = feature("well_i5", "cell_barcode", "combinatorial", group="cell_well", part="i5",
                  whitelist="Published S5xx well index set")
WELL_I7 = feature("well_i7", "cell_barcode", "combinatorial", group="cell_well", part="i7",
                  whitelist="Published N7xx well index set")
N701=il.P7+I7_N701+nx.S7
S502=il.P5+I5_S502+nx.S5

def n701(): return [seg("P7",il.P7,"p7"),seg("i7",I7_N701,"cbc",feature=WELL_I7),seg("s7",nx.S7,"s7")]
def s502(): return [seg("P5",il.P5,"p5"),seg("i5",I5_S502,"cbc",feature=WELL_I5),seg("s5",nx.S5,"s5")]

def tagmented_scene():
    gap=nx.TAGMENTATION_GAP; core=seg("genomic core","X"*24,placeholder=True)
    top=[seg("s5",nx.S5,"s5"),seg("left ME",nx.ME,"me"),seg("left gap","X"*gap,placeholder=True),core]
    bot=[seg("s7",nx.S7,"s7"),seg("right ME",nx.ME,"me"),seg("right gap","X"*gap,placeholder=True),*complement_segments([core])]
    sc=Scene(); sc.strand("top",top,label="nuclear DNA")
    sc.anneal("bottom",bot,to="top",pair=("genomic core'","genomic core"),label="nuclear DNA")
    sc.anneal("left ME bottom",[seg("left ME'",nx.ME_RC,"me")],to="top",pair=("left ME'","left ME"),label="",mod5="p", above=True)
    sc.anneal("right ME bottom",[seg("right ME'",nx.ME_RC,"me")],to="bottom",pair=("right ME'","right ME"),label="",mod5="p")
    return compact_gapped_duplex(sc, top="top", bottom="bottom",
                                left_short="left ME bottom", right_short="right ME bottom",
                                gap_nt=gap)


SEQ_PRIMERS=tuple(sp.NEXTERA[k] for k in ("R1","I1","I2","R2"))
def final_library(insert_nt=34):
    lib=Construct([seg("P5",il.P5,"p5"),seg("i5",I5_S502,"cbc",feature=WELL_I5),seg("s5",nx.S5,"s5"),seg("ME",nx.ME,"me"),
      seg("accessible genomic DNA","X"*insert_nt,placeholder=True),seg("ME reverse complement",nx.ME_RC,"me"),seg("s7 reverse complement",nx.S7_RC,"s7"),
      seg("i7 reverse complement",revcomp(I7_N701),"cbc",feature=WELL_I7),seg("P7 reverse complement",il.P7_RC,"p7")],name="Plate_scATAC-seq library")
    problems=sp.verify(lib,SEQ_PRIMERS)
    if problems: raise ValueError("invalid Plate_scATAC-seq library: "+"; ".join(problems))
    return lib
def primer_landings():
    lib=final_library(); return [(p,sp.locate(lib,p)) for p in SEQ_PRIMERS]

def gap_filled_reference():
    return Construct([
        seg("S5 site", nx.S5, "s5", inferred=True),
        seg("Left mosaic end", nx.ME, "me", inferred=True),
        seg("Unknown genomic interval", "X" * 34, placeholder=True),
        seg("Right mosaic end", nx.ME_RC, "me", inferred=True),
        seg("S7 site", nx.S7_RC, "s7", inferred=True),
    ], name="INFERRED — representative gap-filled S5/S7 fragment")


def index_geometry(reference):
    return PCRGeometry.exact(
        reference,
        PCRPrimer("S502", S502, len(nx.S5)),
        PCRPrimer("N701", N701, len(nx.S7)),
        statement="Published representative S502 and N701 primers face inward on the inferred gap-filled S5/S7 fragment.",
    )


def protocol_graph():
    source="Defining source: https://doi.org/10.1038/s41467-018-07771-0"
    graph=ProtocolGraph("Plate_scATAC-seq",authority=source)
    nuclei=graph.input("nuclei","native nuclei",MaterialKind.BIOLOGICAL,primary=True)
    transposome=graph.input("transposome","Illumina Nextera Tn5 reagent (FC-121-1030)",MaterialKind.MOLECULAR)
    adapter=graph.product("transposome_adapter","Adapter contribution of the Nextera Tn5 reagent",MaterialKind.ADAPTER)
    tn5=graph.product("tn5","Catalytic contribution of the same reagent",MaterialKind.CATALYST)
    graph.react("transposome_roles","Identify adapter and catalyst roles of the Nextera reagent",
                StepKind.GENERIC,((transposome,InputRole.TEMPLATE),),(adapter,tn5),changes_molecule=False)
    buffer=graph.input("tagmentation_mix","THS-seq TD buffer and digitonin",MaterialKind.CONDITION)
    tagged=graph.product("tagmented_nuclei","intact nuclei containing tagmented chromatin",
                         MaterialKind.MOLECULAR,state=tagmented_scene())
    waste=graph.product("tagmentation_waste","candidate non-library tagmentation products",MaterialKind.MOLECULAR)
    tag_program=graph.input("tagmentation_program","37 °C for 30 min",MaterialKind.CONDITION)
    graph.react("tagment","Tagment native nuclei in bulk",StepKind.TAGMENTATION,
                ((nuclei,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),
                 (tn5,InputRole.CATALYST),(buffer,InputRole.CONDITION),(tag_program,InputRole.CONDITION)),(tagged,waste))
    graph.mark_terminal(Terminal(waste.id,Disposition.UNRESOLVED,"Amplification eligibility is not evidence of physical removal of candidate insertion products."))
    stop_buffer=graph.input("tagmentation_stop_buffer","Tris–EDTA tagmentation stop buffer",MaterialKind.CONDITION)
    stopped=graph.product("stopped_tagmentation","Stopped reaction containing tagmented nuclei",
                          MaterialKind.MOLECULAR,state=tagged.state)
    graph.react("stop_tagmentation","Stop bulk tagmentation before sorting",StepKind.QUENCHING,
                ((tagged,InputRole.TEMPLATE),(stop_buffer,InputRole.CONDITION)),(stopped,),changes_molecule=False)
    sorter=graph.input("single_nucleus_sort","one-nucleus-per-well sorting rule",MaterialKind.SELECTION)
    wells=graph.product("single_nucleus_wells","single tagmented nuclei in indexed wells",MaterialKind.MOLECULAR)
    excluded=graph.product("excluded_events","empty wells and multiplet sorting events",MaterialKind.WASTE)
    graph.react("sort","Sort one tagmented nucleus into each pre-indexed well",StepKind.SELECTION,
                ((stopped,InputRole.TEMPLATE),(sorter,InputRole.SELECTION)),(wells,excluded))
    graph.discard(excluded,"empty and multiplet events are excluded from single-cell libraries")
    release=graph.input("release_mix","SDS, proteinase K and Tween-20 release conditions",MaterialKind.CONDITION)
    released=graph.product("released_fragments","Tn5-released tagmented fragments",MaterialKind.MOLECULAR)
    debris=graph.product("protein_debris","solubilized Tn5 and nuclear components",MaterialKind.MOLECULAR)
    graph.react("release","Release Tn5 and nuclear proteins in each well",StepKind.SOLUBILIZATION,
                ((wells,InputRole.TEMPLATE),(release,InputRole.CONDITION)),(released,debris))
    graph.mark_terminal(Terminal(debris.id,Disposition.UNRESOLVED,"Solubilization does not itself establish a physical discarded fraction; detailed recovery remains deferred."))
    polymerase=graph.input("gap_fill_polymerase","gap-fill polymerase",MaterialKind.CATALYST)
    reference = gap_filled_reference()
    filled=graph.product("gap_filled_fragments","gap-filled tagmented fragments",
                         MaterialKind.MOLECULAR, state=reference)
    gap_program=graph.input("gap_fill_program","72 °C for 10 min (Supplementary Methods)",MaterialKind.CONDITION)
    graph.react("gap_fill","Fill the transposition gaps",StepKind.EXTENSION,
                ((released,InputRole.TEMPLATE),(polymerase,InputRole.CATALYST),(gap_program,InputRole.CONDITION)),(filled,))
    s5=graph.input("s5_index_primer","well-specific S5xx primer",MaterialKind.OLIGO,state=Construct(s502()))
    n7=graph.input("n7_index_primer","well-specific N7xx primer",MaterialKind.OLIGO,state=Construct(n701()))
    assay_source = ("Chen et al. Methods, qPCR for library amplification; the linked plot "
                    "is labeled Supplementary Figure 2b in the supplement (Methods cite 1b)")
    # Methods: the qPCR well is the same 20 µl indexing PCR assembly (Supplementary Methods
    # step 1 pre-loads each sorted-nucleus well with S5xx/N7xx Nextera index primer mix).
    assay_template = graph.input("optimization_well", "INFERRED — gap-filled S5/S7 fragments in a separate sorted-nucleus optimization well",
                                 MaterialKind.MOLECULAR, primary=True, source=assay_source,
                                 state=gap_filled_reference(), inferred=True)
    assay_forward = graph.input("optimization_forward", "S5xx Nextera index primer pre-loaded in the optimization well (S502 shown)",
                                MaterialKind.OLIGO, source=assay_source, state=Construct(s502()))
    assay_reverse = graph.input("optimization_reverse", "N7xx Nextera index primer pre-loaded in the same well (N701 shown)",
                                MaterialKind.OLIGO, source=assay_source, state=Construct(n701()))
    assay_mix = graph.input("optimization_polymerase", "NEBNext High-Fidelity 2× PCR Master Mix in the optimization well",
                            MaterialKind.CATALYST, source=assay_source)
    assay_population = final_library()
    assay_preamplified = graph.product("optimization_preamplified", "INFERRED — pre-amplified indexed copies in the optimization well",
                                       MaterialKind.MOLECULAR, state=assay_population, inferred=True)
    initial_program = graph.input("optimization_initial_program",
                                  "72 °C for 5 min then 98 °C for 5 min", MaterialKind.CONDITION)
    prepared_well = graph.product("optimization_after_initial_hold",
                                 "Optimization PCR preparation after the initial extension and denaturation",
                                 MaterialKind.MOLECULAR, state=assay_template.state, inferred=True)
    initial_forward = graph.product("optimization_initial_forward",
                                    "S5xx primer carried in the same well", MaterialKind.OLIGO,
                                    state=assay_forward.state)
    initial_reverse = graph.product("optimization_initial_reverse",
                                    "N7xx primer carried in the same well", MaterialKind.OLIGO,
                                    state=assay_reverse.state)
    initial_enzyme = graph.product("optimization_initial_enzyme",
                                   "Polymerase carried in the same well", MaterialKind.CATALYST)
    graph.react("optimization_initial_hold", "INFERRED — initial extension and denaturation in the optimization well",
                StepKind.EXTENSION, ((assay_template, InputRole.TEMPLATE),
                                     (assay_forward, InputRole.STRUCTURAL),
                                     (assay_reverse, InputRole.STRUCTURAL),
                                     (assay_mix, InputRole.CATALYST),
                                     (initial_program, InputRole.CONDITION)),
                (prepared_well, initial_forward, initial_reverse, initial_enzyme), source=assay_source)
    graph.declare_reviewed_scope((initial_program.id, "optimization_initial_hold"), assay_source)
    graph.react("optimization_preamplify", "Pre-amplify the optimization well for eight cycles",
                StepKind.PCR, ((prepared_well, InputRole.TEMPLATE),
                               (initial_forward, InputRole.STRUCTURAL),
                               (initial_reverse, InputRole.STRUCTURAL), (initial_enzyme, InputRole.CATALYST)),
                (assay_preamplified,), source=assay_source,
                geometry=index_geometry(prepared_well.state))
    assay_aliquot = graph.product("optimization_aliquot", "19 µL transferred to the qPCR plate",
                                  MaterialKind.MOLECULAR, state=assay_preamplified.state, inferred=True)
    assay_rest = graph.product("optimization_remainder", "Other optimization reaction material",
                               MaterialKind.MOLECULAR, state=assay_preamplified.state, inferred=True)
    graph.react("allocate_optimization", "Allocate the pre-amplified aliquot to the qPCR plate",
                StepKind.SPLIT, ((assay_preamplified, InputRole.TEMPLATE),), (assay_aliquot, assay_rest),
                changes_molecule=False, source=assay_source)
    graph.mark_terminal(Terminal(assay_rest.id, Disposition.UNRESOLVED, "Remainder of the optimization preparation."))
    carried_forward = graph.product("optimization_carried_forward",
                                    "S5xx primer carried in the transferred pre-PCR aliquot",
                                    MaterialKind.OLIGO, state=assay_forward.state)
    carried_reverse = graph.product("optimization_carried_reverse",
                                    "N7xx primer carried in the same aliquot", MaterialKind.OLIGO,
                                    state=assay_reverse.state)
    carried_enzyme = graph.product("optimization_carried_enzyme",
                                   "Active polymerase carried with the pre-PCR mix",
                                   MaterialKind.CATALYST)
    graph.react("optimization_carried_reagents", "Identify reagents carried in the transferred aliquot",
                StepKind.GENERIC, ((assay_aliquot, InputRole.TEMPLATE),),
                (carried_forward, carried_reverse, carried_enzyme),
                changes_molecule=False, source=assay_source,
                reason="The Methods add EvaGreen after transferring the optimization reaction. "
                       "The amplification reagents carry forward in that transfer.")
    dye = graph.input("evagreen", "EvaGreen dye added to the transferred aliquot", MaterialKind.MOLECULAR,
                      source=assay_source)
    assay_result = graph.product("optimization_qpcr_result", "Analytical qPCR material", MaterialKind.QC)
    production_cycles = graph.product("chosen_production_cycles", "Source-selected 18 total production cycles",
                                      MaterialKind.CONDITION)
    graph.react("optimization_qpcr", "Continue cycling the transferred aliquot and record fluorescence",
                StepKind.PCR, ((assay_aliquot, InputRole.TEMPLATE), (carried_forward, InputRole.STRUCTURAL),
                               (carried_reverse, InputRole.STRUCTURAL), (carried_enzyme, InputRole.CATALYST),
                               (dye, InputRole.STRUCTURAL)), (assay_result, production_cycles),
                geometry=PCRGeometry.exact(assay_aliquot.state, PCRPrimer("S502", S502, len(nx.S5)),
                                           PCRPrimer("N701", N701, len(nx.S7)),
                                           statement="The carried S5xx/N7xx primers continue on the indexed copies made during pre-amplification; S502/N701 represent the well-specific pair."),
                source=assay_source)
    graph.mark_terminal(Terminal(assay_result.id, Disposition.QC, "Separate analytical well material."))
    graph.declare_reviewed_scope(("optimization_well", "optimization_forward", "optimization_reverse",
                                  "optimization_polymerase", "optimization_preamplify",
                                  "allocate_optimization", "optimization_carried_reagents", "evagreen", "optimization_qpcr"), assay_source)
    library=graph.product("library",final_library().name,MaterialKind.LIBRARY,state=final_library())
    graph.react("indexed_pcr","Amplify with well-specific S5xx/N7xx index primers",StepKind.PCR,
                ((filled,InputRole.TEMPLATE),(s5,InputRole.STRUCTURAL),
                 (n7,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST),
                 (production_cycles,InputRole.CONDITION)),(library,),
                geometry=index_geometry(reference), relations=(MolecularRelation.PCR_PRODUCT,))
    peers = graph.input("other_indexed_wells", "Other indexed PCR products from the plate",
                        MaterialKind.LIBRARY)
    pooled = graph.product("plate_pool", "Pool of separately indexed single-nucleus libraries",
                           MaterialKind.LIBRARY, state=library.state)
    graph.react("pool_plate", "Combine the indexed well reactions into one plate pool",
                StepKind.POOL, ((library, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)), (pooled,))
    column = graph.input("pool_column", "Qiagen MinElute column and Buffer PB",
                         MaterialKind.SELECTION)
    eluate = graph.product("column_eluate", "Combined eluates from the pooled library column",
                           MaterialKind.LIBRARY, state=pooled.state)
    column_waste = graph.product("column_waste", "Column flow-through and washes", MaterialKind.WASTE)
    graph.react("clean_pool", "Purify the plate pool and combine the three column eluates",
                StepKind.CLEANUP, ((pooled, InputRole.TEMPLATE), (column, InputRole.SELECTION)),
                (eluate, column_waste))
    graph.discard(column_waste, "Discarded during the column workup.")
    cutoffs = graph.input("size_cutoffs", "0.5× upper and 1.2× lower SPRI selections",
                          MaterialKind.SELECTION)
    ready = graph.product("sequencing_pool", "Size-selected plate pool for sequencing",
                          MaterialKind.LIBRARY, state=eluate.state)
    offsize = graph.product("offsize", "Nonretained size-selection fractions", MaterialKind.WASTE)
    graph.react("size_select_pool", "Select the pooled library size window with SPRI",
                StepKind.SELECTION, ((eluate, InputRole.TEMPLATE), (cutoffs, InputRole.SELECTION)),
                (ready, offsize))
    graph.discard(offsize, "Material outside the retained size-selected fraction.")
    pool_qc_source = "Chen et al. Supplementary Methods, step 26 and Supplementary Figure 2a"
    qc_aliquot = graph.product("pool_qc_aliquot", "Small analytical contribution from the size-selected pool",
                               MaterialKind.QC, state=ready.state)
    retained_stock = graph.product("retained_stock", "Size-selected library reserved for sequencing",
                                   MaterialKind.LIBRARY, state=ready.state)
    graph.react("allocate_pool_qc", "Reserve a contribution for library concentration and size checks",
                StepKind.SPLIT, ((ready, InputRole.TEMPLATE),), (retained_stock, qc_aliquot),
                changes_molecule=False, source=pool_qc_source)
    qc_method = graph.input("pool_qc_method", "NanoDrop estimate followed by diluted Bioanalyzer assessment",
                            MaterialKind.CONDITION, source=pool_qc_source)
    checked = graph.product("checked_pool_aliquot", "Analytical library material after QC",
                            MaterialKind.QC, state=qc_aliquot.state)
    graph.react("measure_pool_qc", "Check concentration and size distribution on the analytical material",
                StepKind.GENERIC, ((qc_aliquot, InputRole.TEMPLATE), (qc_method, InputRole.CONDITION)),
                (checked,), changes_molecule=False, source=pool_qc_source)
    graph.mark_terminal(Terminal(checked.id, Disposition.QC, "Analytical material outside the retained stock."))
    graph.declare_reviewed_scope(("allocate_pool_qc", "pool_qc_method",
                                  "measure_pool_qc"), pool_qc_source)
    sequencing_source = "Chen et al. Supplementary Methods, step 28"
    instrument = graph.input("sequencing_instrument", "HiSeq 2000 lane or HiSeq 2500 rapid run",
                             MaterialKind.CONDITION, source=sequencing_source)
    sequencing_stock = graph.product("sequencing_stock", "Size-selected plate pool submitted for sequencing",
                                     MaterialKind.LIBRARY, state=retained_stock.state)
    graph.react("submit_pool", "Submit the retained plate pool for sequencing", StepKind.GENERIC,
                ((retained_stock, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (sequencing_stock,), changes_molecule=False, source=sequencing_source)
    graph.declare_reviewed_scope(("sequencing_instrument", "submit_pool",
                                  "sequencing_stock"), sequencing_source)
    graph.sequence(sequencing_stock,SequencingPlan(
        library=final_library(),primers=SEQ_PRIMERS,
        acquired_roles=tuple(p.role for p in SEQ_PRIMERS),
        read_lengths={"Index 1 (i7)":8,"Index 2 (i5)":8},
        read_uses={"Read 1":"include","Index 1 (i7)":"demultiplex",
                   "Index 2 (i5)":"demultiplex","Read 2":"include"}))
    graph.declare_reviewed_scope((
        "nuclei","transposome","transposome_roles","tn5","tagmentation_mix","tagmentation_program","tagment","gap_fill_program",
        "tagmentation_stop_buffer","stop_tagmentation","single_nucleus_sort","sort",
        "release_mix","release","gap_fill_polymerase","gap_fill","s5_index_primer",
        "n7_index_primer","indexed_pcr","library","other_indexed_wells","pool_plate",
        "pool_column","clean_pool","size_cutoffs","size_select_pool","sequencing_pool"),source)
    graph.annotate(SourceDiscrepancy(
        target="gap_fill", title="Published gap-fill timing difference",
        claims=(
            SourceClaim("Chen et al. main text, qPCR optimization", "Gap fill at 72 °C for 5 min."),
            SourceClaim("Chen et al. Supplementary Methods, library preparation", "Gap fill at 72 °C for 10 min.")),
        model_choice="The page follows the 10 min library-preparation instruction.",
        evidence="The supplementary step is the production library recipe represented by this graph.",
        uncertainty="The sources do not establish whether the qPCR and production timings differ intentionally.",
        slot=AnnotationSlot.BEFORE_WORKFLOW))
    return graph.require_publishable()
