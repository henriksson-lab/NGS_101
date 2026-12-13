"""Molecular model for Pi-ATAC-seq; unmapped primer-pair choices infer by default."""
from __future__ import annotations
import illumina as il
from tagmentation import compact_gapped_duplex
import nextera as nx
import seqprimers as sp
from chemdraw import Construct,Scene,Segment,complement_segments,feature
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind, DetailView)

def seg(name,top,tag=None,**kw): return Segment(name=name,top=top,tag=tag,**kw)
def inferred(name,top,tag=None,**kw): return Segment(name=name,top=top,tag=tag,inferred=True,**kw)

def tagmented_scene():
 gap=nx.TAGMENTATION_GAP; core=seg("genomic core","X"*24,placeholder=True)
 top=[inferred("s5",nx.S5,"s5"),inferred("left ME",nx.ME,"me"),seg("left genomic interval opposite gap","X"*gap,placeholder=True),core]
 bot=[inferred("s7",nx.S7,"s7"),inferred("right ME",nx.ME,"me"),seg("right genomic interval opposite gap","X"*gap,placeholder=True),*complement_segments([core])]
 sc=Scene(); sc.strand("top",top,label="fixed nuclear DNA"); sc.anneal("bottom",bot,to="top",pair=("genomic core'","genomic core"),label="fixed nuclear DNA")
 sc.anneal("left ME bottom",[inferred("left ME'",nx.ME_RC,"me")],to="top",pair=("left ME'","left ME"),label="",mod5="p", above=True)
 sc.anneal("right ME bottom",[inferred("right ME'",nx.ME_RC,"me")],to="bottom",pair=("right ME'","right ME"),label="",mod5="p")
 return compact_gapped_duplex(sc, top="top", bottom="bottom",
                             left_short="left ME bottom", right_short="right ME bottom",
                             gap_nt=gap)

AD1_REFERENCE = "AATGATACGGCGACCACCGAGATCTACACTAGATCGCTCGTCGGCAGCGTCAGATGTGTAT"
AD2_REFERENCE = "CAAGCAGAAGACGGCATACGAGATTCGCCTTAGTCTCGTGGGCTCGGAGATGTG"
AD1_FOOTPRINT = len(nx.S5) + len("AGATGTGTAT")
AD2_FOOTPRINT = len(nx.S7) + len("AGATGTG")


def gap_filled_reference(source):
    s5, left_me, left_genomic_interval, core = source.strands["top"].segs
    s7, right_me, right_genomic_interval, _ = source.strands["bottom"].segs
    return Construct([
        s5, left_me, left_genomic_interval, core,
        *complement_segments([s7, right_me, right_genomic_interval]),
    ], name="Representative filled Pi-ATAC precursor")


SEQ_PRIMERS=tuple(sp.NEXTERA[k] for k in ("R1","I1","I2","R2"))
def final_library(insert_nt=34, *, precursor=None):
 body = tuple(precursor) if precursor is not None else (
     inferred("s5",nx.S5,"s5"), inferred("ME",nx.ME,"me"),
     seg("accessible genomic DNA","X"*insert_nt,placeholder=True),
     inferred("ME reverse complement",nx.ME_RC,"me"), inferred("s7 reverse complement",nx.S7_RC,"s7"),
 )
 lib=Construct([inferred("P5",il.P5,"p5"),inferred("i5","I"*8,"cbc",placeholder=True,feature=feature("sample_i5","sample_index","unknown")),*body,
 inferred("i7 reverse complement","J"*8,"cbc",placeholder=True,feature=feature("sample_i7","sample_index","unknown")),inferred("P7 reverse complement",il.P7_RC,"p7")],name="inferred Pi-ATAC-seq library")
 problems=sp.verify(lib,SEQ_PRIMERS)
 if problems: raise ValueError("invalid inferred Pi-ATAC-seq library: "+"; ".join(problems))
 return lib
def primer_landings():
 lib=final_library(); return [(p,sp.locate(lib,p)) for p in SEQ_PRIMERS]

def protocol_graph():
 source="Defining source: https://doi.org/10.1038/s41467-018-07115-y"
 inferred_source=source+" (Pi-ATAC well-to-primer assignment unassigned in this model; linked Buenrostro Ad1/Ad2 family does not identify the chosen pairs)"
 graph=ProtocolGraph("Pi-ATAC-seq",authority=source)
 cells=graph.input("cells","fixed cells",MaterialKind.BIOLOGICAL,primary=True)
 antibodies=graph.input("antibodies","fluorescent protein-detection antibodies",MaterialKind.MOLECULAR)
 stained=graph.product("stained_cells","antibody-stained fixed cells",MaterialKind.BIOLOGICAL)
 unbound=graph.product("unbound_antibody","unbound antibody wash fraction",MaterialKind.WASTE)
 graph.react("antibody_stain","Bind fluorescent antibodies to cellular proteins",StepKind.BINDING,
             ((cells,InputRole.TEMPLATE),(antibodies,InputRole.ANALYTE)),(stained,unbound))
 graph.discard(unbound,"unbound antibodies are removed before cytometric sorting")
 transposome=graph.input("transposome","Nextera-compatible Tn5 transposome",MaterialKind.ADAPTER,
                         inferred=True,source=inferred_source)
 tn5=graph.input("tn5","Tn5 transposase",MaterialKind.CATALYST)
 tagged=graph.product("tagmented_cells","fixed cells containing tagmented chromatin",
                      MaterialKind.MOLECULAR,state=tagmented_scene(),inferred=True,source=inferred_source)
 twaste=graph.product("tagmentation_waste","candidate non-library tagmentation products",MaterialKind.MOLECULAR)
 graph.react("tagment","Tagment antibody-stained cells in bulk",StepKind.TAGMENTATION,
             ((stained,InputRole.TEMPLATE),(transposome,InputRole.STRUCTURAL),
              (tn5,InputRole.CATALYST)),(tagged,twaste))
 graph.mark_terminal(Terminal(twaste.id,Disposition.UNRESOLVED,"Amplification eligibility is not a demonstrated physical discard of candidate insertion products."))
 edta = graph.input("transposition_edta", "EDTA for the transposition quench",
                    MaterialKind.CONDITION)
 stopped = graph.product("quenched_cells", "Tagmented cells after EDTA quench",
                         MaterialKind.MOLECULAR, state=tagged.state)
 graph.react("quench_transposition", "Quench bulk tagmentation with EDTA", StepKind.QUENCHING,
             ((tagged, InputRole.TEMPLATE), (edta, InputRole.CONDITION)), (stopped,))
 pbs = graph.input("sorting_pbs", "PBS for resuspending the cell pellet", MaterialKind.CONDITION)
 ready = graph.product("sorting_cells", "Tagmented cells resuspended for index sorting",
                       MaterialKind.MOLECULAR, state=tagged.state)
 sort_supernatant = graph.product("sorting_prep_supernatant", "Removed post-quench supernatant",
                                  MaterialKind.WASTE)
 graph.react("recover_sorting_cells", "Pellet the cells, remove supernatant and resuspend in PBS",
             StepKind.CLEANUP, ((stopped, InputRole.TEMPLATE), (pbs, InputRole.CONDITION)),
             (ready, sort_supernatant), changes_molecule=False)
 graph.discard(sort_supernatant, "Removed before cells are resuspended for index sorting.")
 graph.declare_reviewed_scope(("transposition_edta", "quench_transposition", "sorting_pbs",
                               "recover_sorting_cells"), "Published Methods, Pi-ATAC of GM12878 cells")
 sorter=graph.input("index_sort","one-cell-per-indexed-well FACS rule",MaterialKind.SELECTION)
 wells=graph.product("single_cell_wells","one protein-profiled cell per indexed well",MaterialKind.MOLECULAR,state=tagged.state)
 excluded=graph.product("excluded_events","empty wells and multiplet events",MaterialKind.WASTE)
 graph.react("sort","Record protein fluorescence and index-sort one cell per well",StepKind.SELECTION,
             ((ready,InputRole.TEMPLATE),(sorter,InputRole.SELECTION)),(wells,excluded))
 graph.discard(excluded,"empty and multiplet sorting events are excluded")
 proteinase=graph.input("proteinase_k","proteinase K reverse-crosslink reagent",MaterialKind.CATALYST)
 released=graph.product("released_fragments","reverse-crosslinked tagmented fragments",MaterialKind.MOLECULAR,state=wells.state)
 graph.react("reverse_crosslinks","Reverse crosslinks overnight at65°C; inactivate proteinase K at80°C for10min",StepKind.DEPROTEINIZATION,
             ((wells,InputRole.TEMPLATE),(proteinase,InputRole.CATALYST)),(released,))
 pcr_source = ("Chen et al. 2018 single-cell library preparation; author Pi-ATAC "
               "protocol DOI 10.17504/protocols.io.q6gdzbw, step 34")
 i5=graph.input("i5_primer","Ad1 contribution to the well PCR",
                MaterialKind.OLIGO, source=pcr_source)
 i7=graph.input("i7_primer","Individual Ad2 contribution selected for the well PCR",
                MaterialKind.OLIGO, source=pcr_source)
 mix = graph.input("gap_fill_mix", "25 µL 2× NEBNext High Fidelity PCR Master Mix",
                   MaterialKind.MOLECULAR)
 gap_pol = graph.product("gap_fill_polymerase", "Polymerase in the NEBNext Master Mix",
                         MaterialKind.CATALYST)
 other_mix = graph.product("gap_fill_mix_components", "Other components of the same Master Mix",
                           MaterialKind.MOLECULAR)
 mix_source = "Chen et al., published single-cell Pi-ATAC library preparation, PMC6214962 line 222"
 graph.react("gap_fill_mix_inventory", "Identify co-present Master Mix contributions",
             StepKind.GENERIC, ((mix, InputRole.TEMPLATE),), (gap_pol, other_mix),
             changes_molecule=False, source=mix_source)
 graph.declare_reviewed_scope((mix.id, "gap_fill_mix_inventory"), mix_source)
 pcr_inputs = ((i5, InputRole.STRUCTURAL), (i7, InputRole.STRUCTURAL),
               (gap_pol, InputRole.CATALYST), (other_mix, InputRole.STRUCTURAL))
 carried = tuple(
     (graph.product("after_gap_fill_" + reagent.id, reagent.label, reagent.kind,
                    state=reagent.state), role)
     for reagent, role in pcr_inputs
 )
 filled_body=gap_filled_reference(released.state)
 filled=graph.product("gap_filled","representative gap-filled tagmented fragment",MaterialKind.MOLECULAR,
                      state=Scene.duplex(list(filled_body)),chemical_state=filled_body,inferred=True)
 graph.react("gap_fill","INFERRED — fill transposition gaps during the 72 °C opening PCR hold",StepKind.EXTENSION,
             ((released,InputRole.TEMPLATE), *pcr_inputs),
             (filled, *(reagent for reagent, _ in carried)))
 final=final_library(precursor=filled.chemical_state)
 reference=PCRGeometry.exact(filled_body,
     PCRPrimer("Buenrostro Ad1.1 reference",AD1_REFERENCE,anneal_nt=AD1_FOOTPRINT,inferred=True),
     PCRPrimer("Buenrostro Ad2.1 reference",AD2_REFERENCE,anneal_nt=AD2_FOOTPRINT,inferred=True),
     statement="The cited predecessor oligos give two compatible inward footprints on this filled class. The physical primers and well assignments in Pi-ATAC remain unassigned.")
 library=graph.product("library",final.name,MaterialKind.LIBRARY,state=final,
                       inferred=True,source=inferred_source)
 graph.react("indexed_pcr","Amplify with well-specific barcoding primers: 20 cycles",StepKind.PCR,
             ((filled,InputRole.TEMPLATE), *carried),(library,),
             source=pcr_source, geometry=PCRGeometry.unavailable(
                 filled.state, reason='The opening hold acts on the released DNA. Step 34 '
                 'names Ad1 and individual Ad2 but leaves their order sequences and selected '
                 'well assignments open. The predecessor footprints below remain conditional.'))
 graph.annotate(DetailView('indexed_pcr', 'INFERRED — Buenrostro Ad1/Ad2 primer comparator',
                           reference.statement, state=reference.rows()[:-1]))
 peers=graph.input("peer_well_libraries","Other indexed single-cell PCR products",MaterialKind.LIBRARY)
 pooled=graph.product("pooled_libraries","Pool of separately indexed Pi-ATAC libraries",
                      MaterialKind.LIBRARY,state=library.state)
 graph.react("pool_libraries","Pool separately indexed single-cell libraries",StepKind.POOL,
             ((library,InputRole.TEMPLATE),(peers,InputRole.TEMPLATE)),(pooled,))
 pool_source = "Wei et al., published Methods, single-cell Pi-ATAC library preparation (PMC6214962, line 222)"
 minelute = graph.input("pooled_minelute", "Qiagen MinElute cleanup of the pooled wells",
                        MaterialKind.SELECTION, source=pool_source)
 bound_wells = graph.product("minelute_bound_pool", "Pooled DNA retained on the MinElute column",
                             MaterialKind.LIBRARY,state=pooled.state)
 removed_from_pool = graph.product("minelute_excluded", "Fractions not recovered from MinElute",
                                   MaterialKind.WASTE)
 graph.react("recover_minelute_pool", "Retain the combined wells on MinElute before PAGE",
             StepKind.CLEANUP, ((pooled,InputRole.TEMPLATE),(minelute,InputRole.SELECTION)),
             (bound_wells, removed_from_pool), source=pool_source, changes_molecule=False)
 graph.discard(removed_from_pool, "Outside the MinElute eluate. Molecular-class recovery remains unassigned.")
 eb = graph.input("minelute_eb", "20 µL Qiagen EB elution buffer", MaterialKind.CONDITION,
                  source=pool_source)
 cleaned_wells = graph.product("minelute_pool", "Pooled DNA recovered in Qiagen EB",
                               MaterialKind.LIBRARY,state=bound_wells.state)
 graph.react("elute_minelute_pool", "Elute the pooled library from MinElute", StepKind.EXTRACTION,
             ((bound_wells,InputRole.TEMPLATE),(eb,InputRole.CONDITION)),
             (cleaned_wells,), source=pool_source, changes_molecule=False)
 graph.declare_reviewed_scope((minelute.id, "recover_minelute_pool", eb.id, "elute_minelute_pool"),
                             pool_source)
 gel=graph.input("gel_selection","6% PAGE and excision of DNA above 150 bp",MaterialKind.SELECTION)
 selected=graph.product("excised_library","Selected Pi-ATAC fragments in the excised gel",
                        MaterialKind.LIBRARY,state=cleaned_wells.state)
 excluded=graph.product("unselected_gel","Gel outside the excised interval",MaterialKind.WASTE)
 graph.react("select_gel","Excise the library interval above 150 bp",StepKind.SELECTION,
             ((cleaned_wells,InputRole.TEMPLATE),(gel,InputRole.SELECTION)),(selected,excluded))
 graph.discard(excluded,"Outside the excised interval.")
 quant_source = ("Chen et al., published Methods, Pi-ATAC library purification, "
                 "quantification, and sequencing (PMC6214962, line 226)")
 mesh = graph.input("gel_mesh", "Punctured 0.5 mL tube in a collection tube",
                    MaterialKind.SELECTION, source=quant_source)
 transferred = graph.product("centrifuged_gel", "Excised gel after transfer spin",
                             MaterialKind.MOLECULAR, state=selected.state)
 graph.react("transfer_gel", "Spin the excised gel into the collection tube",
             StepKind.EXTRACTION, ((selected, InputRole.TEMPLATE), (mesh, InputRole.SELECTION)),
             (transferred,), source=quant_source)
 buffer = graph.input("gel_elution_buffer", "300 µL NaCl, EDTA and SDS elution buffer",
                      MaterialKind.CONDITION, source=quant_source)
 eluate = graph.product("gel_supernatant", "Recovered DNA-containing gel supernatant",
                        MaterialKind.MOLECULAR, state=transferred.state)
 spent_gel = graph.product("spent_gel", "Post-elution gel and retained material",
                            MaterialKind.WASTE)
 graph.react("elute_gel", "Incubate the gel overnight, spin and recover the supernatant",
             StepKind.EXTRACTION, ((transferred, InputRole.TEMPLATE), (buffer, InputRole.CONDITION)),
             (eluate, spent_gel), source=quant_source)
 graph.discard(spent_gel, "Only the supernatant is recovered for DNA purification.")
 column_source = quant_source + "; Zymo ChIP DNA Clean & Concentrator D5205 manual v1.1.0, Product Contents"
 recovery = graph.input("gel_recovery", "Zymo D5205 capped spin-column cleanup of the recovered supernatant",
                        MaterialKind.SELECTION, source=column_source)
 cleaned = graph.product("purified_pool", "Purified Pi-ATAC pool", MaterialKind.LIBRARY,
                         state=eluate.state)
 residual = graph.product("gel_cleanup_waste", "Nonretained Zymo cleanup fraction", MaterialKind.WASTE)
 graph.react("recover_gel_library", "Purify DNA from the recovered supernatant",
             StepKind.CLEANUP, ((eluate, InputRole.TEMPLATE), (recovery, InputRole.SELECTION)),
             (cleaned, residual), source=quant_source)
 graph.discard(residual, "Outside the purified sequencing stock.")
 graph.declare_reviewed_scope(("gel_mesh", "transfer_gel", "gel_elution_buffer", "elute_gel"),
                              quant_source)
 aliquot = graph.product("quantitation_aliquot", "Separate library quantitation sample",
                         MaterialKind.QC, state=cleaned.state)
 retained = graph.product("sequencing_pool", "Pi-ATAC pool retained for sequencing",
                          MaterialKind.LIBRARY, state=cleaned.state)
 graph.react("allocate_quantitation", "Separate a library quantitation aliquot", StepKind.SPLIT,
             ((cleaned, InputRole.TEMPLATE),), (retained, aliquot), source=quant_source)
 chip = graph.input("high_sensitivity_chip", "Agilent High Sensitivity DNA chip",
                    MaterialKind.CONDITION, source=quant_source)
 measured = graph.product("quantified_aliquot", "Recovered DNA concentration measured",
                          MaterialKind.QC)
 graph.react("quantify_pool", "Quantify the recovered Pi-ATAC pool on the Agilent chip",
             StepKind.GENERIC, ((aliquot, InputRole.TEMPLATE), (chip, InputRole.CONDITION)),
             (measured,), changes_molecule=False, source=quant_source)
 graph.mark_terminal(Terminal(measured.id, Disposition.QC, "Separate analytical sample."))
 graph.declare_reviewed_scope(("allocate_quantitation", "high_sensitivity_chip", "quantify_pool"),
                              quant_source)
 instrument = graph.input("sequencer", "Illumina HiSeq at Stanford Functional Genomics Facility",
                          MaterialKind.CONDITION, source=quant_source)
 loaded = graph.product("loaded_sequencing_pool", "Pi-ATAC pool presented for HiSeq acquisition",
                        MaterialKind.LIBRARY, state=retained.state)
 graph.react("sequence_pool_handoff", "Present the retained indexed pool for HiSeq sequencing",
             StepKind.GENERIC, ((retained, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
             (loaded,), source=quant_source, changes_molecule=False)
 graph.declare_reviewed_scope((instrument.id, "sequence_pool_handoff", loaded.id), quant_source)
 graph.sequence(loaded,SequencingPlan(
     library=loaded.state,primers=SEQ_PRIMERS,acquired_roles=("Read 1","Read 2"),
     unassigned_roles=("Index 1 (i7)","Index 2 (i5)"),
     read_lengths={"Read 1":75,"Read 2":75},
     read_uses={"Read 1":"include","Read 2":"include"},
     limitation="The single-cell Pi-ATAC Methods report a HiSeq 4000 paired-end 75-base run. "
                "GSE112200 GSM3060621 (SRX3831241) also used HiSeq 4000, but its experiment is the separately prepared fixed K562 MI-ATAC route. "
                "Index acquisition roles, index cycle counts and well-to-primer assignments remain unassigned for the selected Pi-ATAC pool."))
 graph.declare_reviewed_scope((
     "cells","antibodies","antibody_stain","transposome","tn5","tagment",
     "index_sort","sort","proteinase_k","reverse_crosslinks","gap_fill_polymerase",
     "gap_fill","i5_primer","i7_primer","indexed_pcr","library",
     "peer_well_libraries","pool_libraries","gel_selection","select_gel","gel_recovery",
     "recover_gel_library","sequencing_pool"),source)
 return graph.require_publishable()
