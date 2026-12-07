"""Molecular construct model for scifi-ATAC-seq (Zhang et al., Genome Biology 2024)."""
from __future__ import annotations

import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, feature, revcomp
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from protocol_graph import (AnnotationSlot, DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind, Terminal)


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    return Segment(name=name, top=top, tag=tag, **kw)


SPACER_A = "GATATGTGATAATGAGGAC"
SPACER_B = "TGAATGTGTAGAAGACAGA"
BC_A_EXAMPLE = "CGTAT"
BC_B_EXAMPLE = "TCGGA"
# The paper names no i7 set; CG000209 (Rev G inspected) says each Single Index Kit N
# Set A well is a mix of four 8-nt index oligos, so the read is an unassigned placeholder.
I7_INDEX_NT = 8
R1_SEQ = nx.S5 + SPACER_A
R2_SEQ = nx.S7 + SPACER_B
I1_SEQ = revcomp(R2_SEQ)
I2_SEQ = revcomp(R1_SEQ)
TN5_A = feature("cell_tn5_a", "cell_barcode", "combinatorial", group="cell_id", part="Tn5 A")
TN5_B = feature("cell_tn5_b", "cell_barcode", "combinatorial", group="cell_id", part="Tn5 B")
SAMPLE_I7 = feature("sample_i7", "sample_index", "whitelist",
                    whitelist="10x Single Index Kit N Set A (well not stated; four-oligo mix per well)")
# CG000209 Rev G, Appendix oligo sequences, Step 4.1: SI-PCR Primer B is the 5'
# 22 nt of P5; the Single Index N primer is P7 + 8-nt i7 + s7 (as printed).
SI_PCR_PRIMER_B = il.P5[:22]


def adapter_a() -> list[Segment]:
    return [seg("s5", nx.S5, "s5"), seg("spacer A", SPACER_A),
            seg("Tn5 barcode A", "A" * 5, "cbc", placeholder=True, feature=TN5_A),
            seg("mosaic end", nx.ME, "me")]


def adapter_b() -> list[Segment]:
    return [seg("s7", nx.S7, "s7"), seg("spacer B", SPACER_B),
            seg("Tn5 barcode B", "B" * 5, "cbc", placeholder=True, feature=TN5_B),
            seg("mosaic end", nx.ME, "me")]


def bead_oligo() -> list[Segment]:
    """Unmodified 10x scATAC v1.1 gel-bead oligo from its vendor guide."""
    return [seg("P5", il.P5, "p5"),
            seg("GEM barcode", "C" * 16, "cbc", placeholder=True,
                feature=feature("cell_gem", "cell_barcode", "whitelist", whitelist="10x scATAC v1.1 whitelist", group="cell_id", part="GEM")),
            seg("s5", nx.S5, "s5")]


def indexed_fragment(insert_nt: int = 28) -> Construct:
    return Construct([*adapter_a(), seg("accessible DNA", "X" * insert_nt, placeholder=True),
                      seg("opposite ME reverse complement", nx.ME_RC, "me"),
                      seg("Tn5 barcode B reverse complement", "B" * 5, "cbc", placeholder=True,
                          feature=TN5_B),
                      seg("spacer B reverse complement", revcomp(SPACER_B)),
                      seg("s7 reverse complement", nx.S7_RC, "s7")],
                     name="A/B-indexed accessible fragment")


SEQ_PRIMERS = (
    sp.custom("Read 1", "scifi 1_Read1", R1_SEQ, "Zhang et al. 2024 Additional file 2 Table S1"),
    sp.custom("Index 1 (i7)", "scifi 2_Index1(i7)", I1_SEQ, "Zhang et al. 2024 Additional file 2 Table S1"),
    sp.custom("Index 2 (i5)", "scifi 3_Index2(i5)", I2_SEQ, "Zhang et al. 2024 Additional file 2 Table S1"),
    sp.custom("Read 2", "scifi 4_Read2", R2_SEQ, "Zhang et al. 2024 Additional file 2 Table S1"),
)


def final_library(insert_nt: int = 28) -> Construct:
    lib = Construct([
        *bead_oligo(), seg("spacer A", SPACER_A),
        seg("Tn5 barcode A", "A" * 5, "cbc", placeholder=True,
            feature=TN5_A),
        seg("mosaic end", nx.ME, "me"),
        seg("accessible genomic DNA", "X" * insert_nt, placeholder=True),
        seg("opposite ME reverse complement", nx.ME_RC, "me"),
        seg("Tn5 barcode B reverse complement", "B" * 5, "cbc", placeholder=True,
            feature=TN5_B),
        seg("spacer B reverse complement", revcomp(SPACER_B)),
        seg("s7 reverse complement", nx.S7_RC, "s7"),
        seg("i7 sample index read", "N" * I7_INDEX_NT, "cbc", placeholder=True,
            feature=SAMPLE_I7),
        seg("P7 reverse complement", il.P7_RC, "p7"),
    ], name="scifi-ATAC-seq sequencing library")
    problems = sp.verify(lib, SEQ_PRIMERS)
    if problems:
        raise ValueError("invalid final scifi-ATAC-seq construct: " + "; ".join(problems))
    return lib


def droplet_indexed_fragment(insert_nt: int = 28) -> Construct:
    return Construct([
        *bead_oligo(),seg("spacer A",SPACER_A),
        seg("Tn5 barcode A","A"*5,"cbc",placeholder=True,
            feature=TN5_A),
        seg("mosaic end",nx.ME,"me"),seg("accessible genomic DNA","X"*insert_nt,placeholder=True),
        seg("opposite ME reverse complement",nx.ME_RC,"me"),
        seg("Tn5 barcode B reverse complement","B"*5,"cbc",placeholder=True,
            feature=TN5_B),
        seg("spacer B reverse complement",revcomp(SPACER_B)),
        seg("s7 reverse complement",nx.S7_RC,"s7")],
        name="GEM-indexed scifi-ATAC fragment")


def si_pcr_forward() -> Construct:
    return Construct([seg("SI-PCR Primer B (P5 5' 22 nt)", SI_PCR_PRIMER_B, "p5")],
                     name="10x SI-PCR Primer B")


def si_pcr_reverse() -> Construct:
    return Construct([seg("P7", il.P7, "p7"),
                      seg("i7 sample index", "N" * I7_INDEX_NT, "cbc", placeholder=True,
                          feature=SAMPLE_I7),
                      seg("s7", nx.S7, "s7")], name="10x Single Index N i7 primer")


def final_scene() -> Scene:
    return Scene.duplex(list(final_library()), label="library")


def protocol_graph() -> ProtocolGraph:
    source=("Defining source: Zhang et al., Genome Biology 25:90 (2024), "
            "https://doi.org/10.1186/s13059-024-03235-5 (Additional files 1-2); "
            "droplet chemistry: 10x CG000209 v1.1 guide (cited Rev E and comparator Rev G inspected)")
    graph=ProtocolGraph("scifi-ATAC-seq",authority=source)
    nuclei=graph.input("nuclei","permeabilized nuclei",MaterialKind.BIOLOGICAL,primary=True)
    adapter_a_input=graph.input("adapter_a","Tn5 A barcode adapter",MaterialKind.ADAPTER,
                                state=tuple(adapter_a()))
    adapter_b_input=graph.input("adapter_b","Tn5 B barcode adapter",MaterialKind.ADAPTER,
                                state=tuple(adapter_b()))
    tn5=graph.input("tn5","Tn5 transposase",MaterialKind.CATALYST)
    indexed=graph.product("indexed_fragments","Tagmented nuclei; representative A/B fragment shown",
                          MaterialKind.MOLECULAR,
                          state=indexed_fragment())
    graph.react("tagment","Tagment nuclei in plate wells with one A/B barcode pair",
                StepKind.TAGMENTATION,
                ((nuclei,InputRole.TEMPLATE),(adapter_a_input,InputRole.STRUCTURAL),
                 (adapter_b_input,InputRole.STRUCTURAL),(tn5,InputRole.CATALYST)),
                (indexed,))
    handoff_source = "Zhang et al., published Additional file 1, §V.3–7"
    stop_buffer = graph.input("tagmentation_stop_buffer", "Tris-HCl, EDTA and BSA stop buffer",
                              MaterialKind.CONDITION, source=handoff_source)
    stopped = graph.product("stopped_tagmentation_well", "Tagmented nuclei after addition of stop buffer",
                            MaterialKind.MOLECULAR, state=indexed.state)
    graph.react("stop_tagmentation", "Add stop buffer before pooling nuclei", StepKind.GENERIC,
                ((indexed, InputRole.TEMPLATE), (stop_buffer, InputRole.CONDITION)), (stopped,),
                changes_molecule=False, source=handoff_source)
    peers=graph.input("peer_wells","Tagmented nuclei after addition of stop buffer in the other wells",
                      MaterialKind.MOLECULAR)
    pooled=graph.product("pooled_nuclei","pooled plate-indexed nuclei",MaterialKind.MOLECULAR,
                         state=indexed_fragment())
    graph.react("pool","Pool the 96 tagmentation wells",StepKind.POOL,
                ((stopped,InputRole.TEMPLATE),(peers,InputRole.TEMPLATE)),(pooled,),
                changes_molecule=False)
    wash = graph.input("nuclei_pool_workup", "Diluted nuclei buffer, filtration and pellet recovery",
                       MaterialKind.SELECTION, source=handoff_source)
    recovered = graph.product("prepared_nuclei", "Recovered indexed nuclei resuspended for GEM loading",
                              MaterialKind.MOLECULAR, state=pooled.state)
    separated = graph.product("pool_workup_removed", "Removed liquid and nonretained material",
                              MaterialKind.WASTE)
    graph.react("prepare_pool_for_gems", "Wash, filter and recover pooled tagmented nuclei",
                StepKind.CLEANUP, ((pooled, InputRole.TEMPLATE), (wash, InputRole.SELECTION)),
                (recovered, separated), changes_molecule=False, source=handoff_source)
    graph.discard(separated, "Excluded from the retained nuclei loaded into the chip.")
    graph.declare_reviewed_scope((stop_buffer.id, "stop_tagmentation", stopped.id, peers.id, "pool",
                                  wash.id, "prepare_pool_for_gems", recovered.id), handoff_source)
    droplets=graph.input("droplet_device","overloaded 10x scATAC v1.1 channel",
                         MaterialKind.CONDITION)
    productive=graph.product("productive_droplets","droplets with plate-indexed nuclei and gel bead",
                              MaterialKind.MOLECULAR,state=indexed_fragment())
    empty=graph.product("unproductive_droplets","droplets without usable nucleus/bead combinations",
                        MaterialKind.WASTE)
    graph.react("partition","Overload pooled nuclei into the 10x scATAC channel",
                StepKind.PARTITION,
                ((recovered,InputRole.TEMPLATE),(droplets,InputRole.CONDITION)),(productive,empty))
    graph.discard(empty,"unproductive droplets do not contribute library molecules")
    bead=graph.input("bead_oligo","10x scATAC v1.1 gel-bead oligo",MaterialKind.ADAPTER,
                     state=tuple(bead_oligo()))
    polymerase=graph.input("gap_fill_polymerase","gap-fill and linear-extension polymerase",
                           MaterialKind.CATALYST)
    gem_source = "10x CG000209 Rev E, Step 2.5 and Appendix p. 49, delegated by Additional file 1 VI.1"
    filled = graph.product("gem_opening_product", "GEM DNA preparation after the opening hold",
                           MaterialKind.MOLECULAR, state=productive.state)
    graph.react("gem_opening", "Initial gap-fill hold in the assembled GEM reaction",
                StepKind.EXTENSION,
                ((productive,InputRole.TEMPLATE),(polymerase,InputRole.CATALYST)),
                (filled,), source=gem_source)
    graph.declare_reviewed_scope(("gem_opening",), gem_source)
    duplex_reference = droplet_indexed_fragment()
    extended_state = Scene()
    extended_state.strand("bead-primed copy", duplex_reference.segments,
                          label="Selected single-stranded GEM-barcoded copy")
    extended=graph.product("droplet_indexed",duplex_reference.name,MaterialKind.MOLECULAR,
                           state=extended_state)
    graph.react("droplet_extension","Linearly extend from the bead primer to add P5 and GEM barcode",
                StepKind.EXTENSION,
                ((filled,InputRole.TEMPLATE),(bead,InputRole.STRUCTURAL),
                 (polymerase,InputRole.CATALYST)),(extended,), source=gem_source)
    cleanup_supply=graph.input("post_gem_cleanup_supply",
        "Published Additional file 1 VI.1: delegated v1.1 Rev E post-GEM cleanup",
        MaterialKind.SELECTION)
    cleaned=graph.product("cleaned_gem_dna","Recovered GEM-barcoded DNA including candidate library molecules",
                          MaterialKind.MOLECULAR,state=extended_state)
    removed=graph.product("post_gem_removed","Separated post-GEM workup fractions; composition unassigned",
                          MaterialKind.WASTE)
    graph.react("post_gem_cleanup","Recover DNA after the source-delegated post-GEM cleanup",
                StepKind.CLEANUP,((extended,InputRole.TEMPLATE),(cleanup_supply,InputRole.SELECTION)),
                (cleaned,removed))
    graph.discard(removed,"Separated from the retained GEM-barcoded DNA by the source workup")
    aliquot=graph.product("qpcr_aliquot","Analytical aliquot of 1 µl cleaned DNA",
                          MaterialKind.MOLECULAR,state=extended_state)
    production=graph.product("retained_dna","Retained 40 µl cleaned DNA for sample-index PCR",
                             MaterialKind.MOLECULAR,state=extended_state)
    graph.react("split_qpcr","Withdraw the analytical aliquot and retain the production DNA",StepKind.SPLIT,
                ((cleaned,InputRole.TEMPLATE),),(aliquot,production))
    qpcr_f=graph.input("qpcr_forward","scifi-qPCR-F",MaterialKind.OLIGO,
                       state=Construct([seg("S5 and spacer A",R1_SEQ)]))
    qpcr_r=graph.input("qpcr_reverse","scifi-qPCR-R",MaterialKind.OLIGO,
                       state=Construct([seg("S7 and spacer B",R2_SEQ)]))
    qpcr_mix=graph.input("qpcr_mix","Analytical Luna Universal qPCR Master Mix",MaterialKind.CATALYST)
    water=graph.input("qpcr_water","Analytical nuclease-free water",MaterialKind.CONDITION)
    measured=graph.product("qpcr_measurement","Amplified analytical aliquot with fluorescence measurement",
                           MaterialKind.QC)
    conditions=graph.product("production_cycles","Production cycle decision from analytical qPCR profile",
                             MaterialKind.CONDITION)
    graph.react("qpcr","Measure the cleaned aliquot by separate real-time PCR",StepKind.PCR,
                ((aliquot,InputRole.TEMPLATE),(qpcr_f,InputRole.STRUCTURAL),(qpcr_r,InputRole.STRUCTURAL),
                 (qpcr_mix,InputRole.CATALYST),(water,InputRole.CONDITION)),(measured,conditions),
                geometry=StrandPCRGeometry(
                    aliquot.state,
                    (PCRStrandContact("bead-primed copy", qpcr_r.id, qpcr_r.state, len(R2_SEQ)),),
                    "The published analytical reverse primer pairs with the retained B-side "
                    "interval in the represented GEM strand. The forward contact is shown "
                    "separately on a conditional daughter duplex."))
    qc_reference = PCRGeometry.exact(
        duplex_reference, PCRPrimer("scifi-qPCR-F", R1_SEQ, len(R1_SEQ)),
        PCRPrimer("scifi-qPCR-R", R2_SEQ, len(R2_SEQ)),
        statement="Published Additional file 1 prints the two analytical oligos. This paired "
                  "reference represents the substrate after successful first copying.")
    graph.annotate(DetailView("qpcr", "INFERRED — analytical contacts after first copying",
                              qc_reference.statement, state=qc_reference.rows()[:-1]))
    graph.mark_terminal(Terminal(measured.id,Disposition.QC,
                                 "Only the cycle decision is used for the production library."))
    vendor_oligos="10x CG000209 Rev E and Rev G, Appendix oligo sequences, Protocol Step 4.1"
    forward=graph.input("pcr_forward","P5-side sample-index PCR primer (SI-PCR Primer B)",
                        MaterialKind.OLIGO,source=vendor_oligos,state=si_pcr_forward())
    reverse=graph.input("pcr_reverse","indexed P7-side sample-index PCR primer (Single Index N)",
                        MaterialKind.OLIGO,source=vendor_oligos,state=si_pcr_reverse())
    pcr_pol=graph.input("pcr_polymerase","sample-index PCR polymerase",MaterialKind.CATALYST)
    final=final_library()
    library=graph.product("library",final.name,MaterialKind.LIBRARY,state=final)
    graph.react("library_pcr","Select the B end and add the i7/P7 sample index",
                StepKind.PCR,
                ((production,InputRole.TEMPLATE),(forward,InputRole.STRUCTURAL),
                 (reverse,InputRole.STRUCTURAL),(pcr_pol,InputRole.CATALYST),
                 (conditions,InputRole.CONDITION)),(library,),
                geometry=StrandPCRGeometry(
                    production.state,
                    (PCRStrandContact("bead-primed copy", reverse.id, reverse.state, len(nx.S7)),),
                    "The Rev E indexed reverse primer pairs through its S7 footprint on the "
                    "retained B-side interval. The P5-side contact follows successful first "
                    "copying. The actual sample-index member remains unassigned."))
    index_reference = PCRGeometry.exact(
        duplex_reference, PCRPrimer("SI-PCR Primer B", SI_PCR_PRIMER_B),
        PCRPrimer("Single Index N i7 primer", "".join(x.top for x in si_pcr_reverse()),
                  anneal_nt=len(nx.S7)),
        statement="CG000209 Rev E, Appendix p. 49, establishes the primer families. The "
                  "paired view is conditional on successful first copying; assay index member "
                  "and occupancy remain open.")
    graph.annotate(DetailView("library_pcr", "INFERRED — indexing contacts after first copying",
                              index_reference.statement, state=index_reference.rows()[:-1]))
    selection_source = "10x CG000209 Rev G, Step 4.2 (kit reference; exact study revision unresolved)"
    first_beads = graph.input("index_selection_first_beads", "First SPRIselect addition",
                              MaterialKind.SELECTION)
    supernatant = graph.product("index_selection_supernatant", "Transferred first SPRI supernatant",
                                MaterialKind.MOLECULAR, state=final, inferred=True)
    first_pellet = graph.product("index_selection_first_pellet", "Excluded first SPRI bead fraction",
                                 MaterialKind.WASTE)
    graph.react("index_selection_first", "INFERRED — retain the first SPRI supernatant",
                StepKind.CLEANUP, ((library, InputRole.TEMPLATE),(first_beads, InputRole.SELECTION)),
                (supernatant, first_pellet), changes_molecule=False, source=selection_source)
    graph.discard(first_pellet, "Excluded by transferring the first supernatant in the kit workup.")
    second_beads = graph.input("index_selection_second_beads", "Second SPRIselect addition",
                               MaterialKind.SELECTION)
    eluate = graph.product("index_selection_eluate", "Size-selected indexed ATAC library in EB",
                           MaterialKind.LIBRARY, state=final, inferred=True)
    waste = graph.product("index_selection_waste", "Second SPRI supernatant and washes", MaterialKind.WASTE)
    graph.react("index_selection_second", "INFERRED — retain the second bead fraction, wash and elute",
                StepKind.CLEANUP,
                ((supernatant, InputRole.TEMPLATE),(second_beads, InputRole.SELECTION)),
                (eluate, waste), changes_molecule=False, source=selection_source)
    graph.discard(waste, "Excluded during the kit workup; class-specific recovery remains unresolved.")
    graph.declare_reviewed_scope((first_beads.id, "index_selection_first", second_beads.id,
                                  "index_selection_second", eluate.id), selection_source)
    pool_source = "Published Additional file 1, Supplementary Methods VI.5"
    balance_library = graph.input("balance_library", "Prepared library from an unrelated experiment",
                                  MaterialKind.MOLECULAR, source=pool_source)
    sequencing_pool = graph.product("sequencing_pool", "Pool containing the indexed scifi-ATAC library",
                                    MaterialKind.LIBRARY, state=final)
    graph.react("pool_for_sequencing", "Combine the indexed library with a prepared balance library",
                StepKind.POOL, ((eluate, InputRole.TEMPLATE), (balance_library, InputRole.TEMPLATE)),
                (sequencing_pool,), source=pool_source)
    graph.declare_reviewed_scope(("balance_library","pool_for_sequencing","sequencing_pool"),
                                 pool_source)
    run_source = 'Published scifi-ATAC Additional file 1, Supplementary Methods VI.5'
    platform = graph.input("sequencing_platform", 'Illumina NovaSeq 6000 S4, dual-index mode',
                           MaterialKind.CONDITION, source=run_source)
    submitted = graph.product("submitted_library", "Physically retained library submitted for acquisition",
                              MaterialKind.LIBRARY, state=sequencing_pool.state)
    graph.react("submit_library", 'Submit the balanced scifi-ATAC pool for the custom-primer run',
                StepKind.GENERIC, ((sequencing_pool, InputRole.TEMPLATE), (platform, InputRole.CONDITION)),
                (submitted,), changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope((platform.id, "submit_library", submitted.id), run_source)
    graph.sequence(submitted,SequencingPlan(
        library=final,primers=SEQ_PRIMERS,
        acquired_roles=("Read 1","Index 1 (i7)","Index 2 (i5)","Read 2"),
        limitation="The published maize libraries used custom primers on NovaSeq 6000 S4 in dual-index mode. "
                   "Inline Tn5 tags are extracted before genomic alignment. "
                   "The raw template and index cycle counts are unassigned.",
        read_uses={"Read 1":"extract_then_include","Index 1 (i7)":"demultiplex",
                   "Index 2 (i5)":"extract","Read 2":"extract_then_include"}))
    graph.declare_reviewed_scope((
        "nuclei","adapter_a","adapter_b","tn5","tagment",
        "droplet_device","partition","bead_oligo","gap_fill_polymerase",
        "droplet_extension","post_gem_cleanup_supply","post_gem_cleanup","split_qpcr",
        "qpcr_forward","qpcr_reverse","qpcr_mix","qpcr_water","qpcr","pcr_forward","pcr_reverse","pcr_polymerase",
        "library_pcr","library"),source)
    graph.annotate(SourceDiscrepancy(
        target="tagment", title="A/B plate axes in the published Methods",
        claims=(
            SourceClaim("Zhang et al. Methods 'Indexed Tn5 tagmentation and pooling' and Supplementary Methods III.5-6",
                        "Place 12 A adapters by rows and 8 B adapters by columns."),
            SourceClaim("Zhang et al. Results, two-sided barcode rationale",
                        "The plate has 8 rows by 12 columns, with 15 µL in 8 rows and 10 µL in 12 columns.")),
        model_choice="Twelve A adapters occupy columns and eight B adapters occupy rows.",
        evidence="That orientation fits the 8-by-12 plate and the published adapter counts.",
        uncertainty="The Methods axis wording is unresolved; individual well assignments need the experimental plate map.",
        slot=AnnotationSlot.INTRO))
    graph.annotate(SourceDiscrepancy(
        target="tagment", title="B-adapter count in the supplement",
        claims=(
            SourceClaim("Supplementary Methods step II.1", "States 18 Tn5-ME-Bx adapters."),
            SourceClaim("Supplementary Table S1 and the remaining Methods", "List eight B adapters, B1–B8.")),
        model_choice="The graph uses the eight B members printed in Table S1.",
        evidence="Only B1–B8 are listed, and eight B by twelve A yields the stated 96 combinations.",
        uncertainty="The source does not publish a formal correction of the number 18.",
        slot=AnnotationSlot.INTRO))
    graph.annotate(SourceDiscrepancy(
        target="tagment", title="Separate versus mixed Tn5 loading",
        claims=(
            SourceClaim("Main Methods, Tn5 loading", "Annealed A and B adapters are mixed 1:1 before addition to Tn5."),
            SourceClaim("Supplementary Methods, Tn5 assembly", "Load A and B adapters in separate Tn5 stocks (2 µL + 15 µL and 3 µL + 25 µL diluted Tn5).")),
        model_choice="The graph follows separate A- and B-loaded transposomes for combinatorial plating.",
        evidence="The supplement's separate stocks can preserve the intended A-by-B well identities.",
        uncertainty="The main Methods may describe a different preparation; its relation to the plated experiment is unclear.",
        slot=AnnotationSlot.INTRO))
    return graph.require_publishable()
