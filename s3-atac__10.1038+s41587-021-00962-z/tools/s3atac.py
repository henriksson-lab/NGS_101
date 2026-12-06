"""Molecular construct model for s3-ATAC (Mulqueen et al., 2021).

The representative index sequences are transcribed from Supplementary Tables 2, 4 and
5.  Everything shared with Illumina/Nextera chemistry is assembled from ``lib/`` rather
than copied here.
"""
from __future__ import annotations

from dataclasses import replace

import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (Disposition, Terminal, InputRole,MaterialKind,ProtocolGraph,SequencingPlan,StepKind)


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    return Segment(name=name, top=top, tag=tag, **kw)


# Representative wells from the source tables.  The protocol uses 96 Tn5, 32 i7 and
# 64 i5 sequences; one real member of each set keeps the molecular drawings legible.
TN5_INDEX = "GAACCGCG"       # SBS12_18_UME_sci_1
I7_OLIGO_INDEX = "TCGCCTTA"  # PCR_i7_P7.S701
I5_OLIGO_INDEX = "CCTTAAGA"  # PCR_A_i5_A
SBS12_PARTIAL = il.TRUSEQ_READ2[-18:]
LNA_ME_POSITIONS = (10, 12, 14, 16, 18)


def tn5_transfer() -> list[Segment]:
    """Transferred strand of the single indexed U-ME adaptor used in a well."""
    return [
        seg("partial TruSeq Read 2", SBS12_PARTIAL, "r2"),
        seg("Tn5 barcode", TN5_INDEX, "cbc",
            feature=feature("cell_tn5", "cell_barcode", "combinatorial", group="cell_id", part="Tn5")),
        seg("dU", "U", "w1", placeholder=True, bottom="A"),
        seg("mosaic end", nx.ME, "me"),
    ]


def tn5_bottom() -> list[Segment]:
    """Phosphorylated, non-transferred strand paired to the mosaic end."""
    return [seg("mosaic end reverse complement", nx.ME_RC, "me")]


def switching_oligo() -> list[Segment]:
    """A14-ME oligo; the ME contains LNA at positions 10, 12, 14, 16 and 18."""
    return [seg("s5", nx.S5, "s5"), seg("LNA mosaic end", nx.ME, "me")]


def i7_pcr_primer() -> list[Segment]:
    return [seg("P7", il.P7, "p7"), seg("i7", I7_OLIGO_INDEX, "cbc",
                feature=feature("cell_i7", "cell_barcode", "combinatorial", group="cell_id", part="i7")),
            seg("TruSeq Read 2", il.TRUSEQ_READ2, "r2")]


def i5_pcr_primer() -> list[Segment]:
    return [seg("P5", il.P5, "p5"), seg("i5", I5_OLIGO_INDEX, "cbc",
                feature=feature("cell_i5", "cell_barcode", "combinatorial", group="cell_id", part="i5")),
            seg("s5", nx.S5, "s5")]


def transposome_scene() -> Scene:
    """Loaded adaptor.  ``Scene.anneal`` makes an incorrect ME bottom impossible."""
    sc = Scene()
    sc.strand("transfer", tn5_transfer(), label="transferred")
    sc.anneal("bottom", tn5_bottom(), to="transfer",
              pair=("mosaic end reverse complement", "mosaic end"),
              label="Tn5-bound", mod5="p")
    sc.mark("transfer", "dU", "polymerase stop")
    return sc


def tagmented_scene() -> Scene:
    """A symmetrically tagmented fragment before gap fill.

    Both transferred adaptors are attached to genomic 5' ends.  The 9-nt regions beside
    the joins are left single-stranded, as required by the staggered Tn5 cut.
    """
    gap = nx.TAGMENTATION_GAP
    core = seg("genomic core", "X" * 24, placeholder=True)
    top = [*tn5_transfer(), seg("left 9-nt gap", "X" * gap, placeholder=True), core]
    bottom = [*tn5_transfer(), seg("right 9-nt gap", "X" * gap, placeholder=True),
              *complement_segments([core])]
    sc = Scene()
    sc.strand("top", top, label="DNA")
    sc.anneal("bottom", bottom, to="top", pair=("genomic core'", "genomic core"),
              label="DNA")
    sc.anneal("left ME bottom", tn5_bottom(), to="top",
              pair=("mosaic end reverse complement", "mosaic end"), label="", mod5="p")
    sc.anneal("right ME bottom", tn5_bottom(), to="bottom",
              pair=("mosaic end reverse complement", "mosaic end"), label="", mod5="p",
              above=True)
    sc.mark("top", "left 9-nt gap", "unfilled on the opposite strand")
    sc.mark("bottom", "right 9-nt gap", "unfilled on the opposite strand")
    return sc


def gap_filled_strand(insert_nt: int = 28) -> Construct:
    """One strand after NPM closes its 9-nt gap and stops before the adaptor dU."""
    return Construct([
        *tn5_transfer(),
        seg("accessible genomic DNA", "X" * insert_nt, placeholder=True),
        seg("copied mosaic end", nx.ME_RC, "me"),
    ], name="gap-filled s3-ATAC strand")


def switching_scene(insert_nt: int = 28) -> Scene:
    """Blocked A14-ME annealed as the template for addition of copied s5."""
    target = gap_filled_strand(insert_nt)
    sc = Scene()
    sc.strand("target", list(target), label="target")
    sc.anneal("A14-ME", switching_oligo(), to="target",
              pair=("LNA mosaic end", "copied mosaic end"),
              label="switch oligo", mod3="/3InvdT/")
    sc.arrow("target", "NPM copies s5 from the blocked template")
    return sc


def switched_strand(insert_nt: int = 28) -> Construct:
    """Adapter-switched strand produced by the scene above."""
    return Construct([
        *gap_filled_strand(insert_nt),
        seg("copied s5", nx.S5_RC, "s5"),
    ], name="adapter-switched s3-ATAC strand")


def first_i5_copy(template: Construct) -> PrimerExtension:
    return PrimerExtension(
        template, Construct(i5_pcr_primer(), name="Indexed i5 primer"), len(nx.S5),
        "Published Supplementary Table 1 specifies that i5 primes first and Q5U copies across dU.",
    )


def i5_copied_strand(extension: PrimerExtension) -> Construct:
    product = extension.product()
    return Construct([
        replace(part, name="base copied opposite dU", placeholder=False)
        if part.bottom == "U" else part
        for part in product
    ], name="First i5-primed copy with a new i7 binding site")


SEQ_PRIMERS = tuple([
    sp.NEXTERA["R1"],
    sp.TRUSEQ["I1"],
    sp.NEXTERA["I2"],
    sp.TRUSEQ["R2"],
])


def final_library(insert_nt: int = 28) -> Construct:
    """Final duplex, represented by its P5-to-P7' strand.

    Primer verification is part of construction: a caller cannot obtain a final library
    whose declared standard sequencing primers do not land uniquely.
    """
    lib = Construct([
        seg("P5", il.P5, "p5"),
        seg("i5", I5_OLIGO_INDEX, "cbc",
            feature=feature("cell_i5", "cell_barcode", "combinatorial", group="cell_id", part="i5")),
        seg("s5", nx.S5, "s5"),
        seg("mosaic end", nx.ME, "me"),
        seg("accessible genomic DNA", "X" * insert_nt, placeholder=True),
        seg("opposite mosaic end", nx.ME_RC, "me"),
        seg("base opposite dU", "A", "w1"),
        seg("Tn5 barcode, read orientation", revcomp(TN5_INDEX), "cbc",
            feature=feature("cell_tn5", "cell_barcode", "combinatorial", group="cell_id", part="Tn5")),
        seg("TruSeq Read 2 reverse complement", revcomp(il.TRUSEQ_READ2), "r2"),
        seg("i7, read orientation", revcomp(I7_OLIGO_INDEX), "cbc",
            feature=feature("cell_i7", "cell_barcode", "combinatorial", group="cell_id", part="i7")),
        seg("P7 reverse complement", il.P7_RC, "p7"),
    ], name="s3-ATAC sequencing library")
    problems = sp.verify(lib, SEQ_PRIMERS)
    if problems:
        raise ValueError("invalid final s3-ATAC construct: " + "; ".join(problems))
    return lib


def primer_landings(lib: Construct | None = None) -> list[tuple[sp.SeqPrimer, sp.Landing]]:
    """All declared primer sites, refusing a missing or ambiguous landing."""
    lib = lib or final_library()
    out = []
    for primer in SEQ_PRIMERS:
        hit = sp.locate(lib, primer)
        if hit is None:
            raise ValueError(f"{primer.name} does not land on {lib.name}")
        out.append((primer, hit))
    return out


def read2_layout() -> list[tuple[str, str]]:
    """Cycle spans before Read 2 reaches genomic DNA, derived from the construct."""
    lib = final_library()
    ordered = [
        ("Tn5 barcode", lib.get("Tn5 barcode, read orientation")),
        ("T copied opposite dU", lib.get("base opposite dU")),
        ("mosaic end", lib.get("opposite mosaic end")),
    ]
    rows, cycle = [], 1
    for label, segment in ordered:
        end = cycle + len(segment) - 1
        rows.append((str(cycle) if cycle == end else f"{cycle}&ndash;{end}", label))
        cycle = end + 1
    rows.append((f"{cycle}&ndash;", "accessible genomic DNA"))
    return rows


def protocol_graph() -> ProtocolGraph:
    source="Defining source: https://doi.org/10.1038/s41587-021-00962-z"
    graph=ProtocolGraph("s3-ATAC",authority=source)
    nuclei=graph.input("nuclei","permeabilized nuclei",MaterialKind.BIOLOGICAL,primary=True)
    transposome=graph.input("indexed_transposome","indexed U-ME transposome",
                            MaterialKind.ADAPTER,state=transposome_scene())
    tn5=graph.input("tn5","Tn5 transposase",MaterialKind.CATALYST)
    tagged=graph.product("tagmented_fragments","symmetrically U-ME-tagmented accessible chromatin",
                         MaterialKind.MOLECULAR,state=tagmented_scene())
    waste=graph.product("tagment_waste","candidate non-library tagmentation products",MaterialKind.MOLECULAR)
    graph.react("tagment","Tagment accessible chromatin with indexed U-ME transposomes",
                StepKind.TAGMENTATION,
                ((nuclei,InputRole.TEMPLATE),(transposome,InputRole.STRUCTURAL),
                 (tn5,InputRole.CATALYST)),(tagged,waste))
    graph.mark_terminal(Terminal(waste.id,Disposition.UNRESOLVED,"Candidate insertion products and their physical recovery remain unresolved."))
    handoff_source = source + "; Methods, s3-ATAC library preparation, lines 120–126"
    sorting = graph.input("tagged_nuclei_sort", "DAPI-guided nuclei sorting into TD buffer",
                          MaterialKind.SELECTION, source=handoff_source)
    selected = graph.product("sorted_tagged_nuclei", "Tagmented nuclei selected for each destination well",
                             MaterialKind.MOLECULAR, state=tagged.state)
    excluded = graph.product("excluded_sort_events", "Material outside the nuclei sorting gate",
                             MaterialKind.WASTE)
    graph.react("select_tagged_nuclei", "Sort tagmented nuclei into destination wells",
                StepKind.SELECTION, ((tagged, InputRole.TEMPLATE), (sorting, InputRole.SELECTION)),
                (selected, excluded), changes_molecule=False, source=handoff_source)
    graph.discard(excluded, "The excluded sort fraction does not enter the destination wells.")
    sds = graph.input("sds_release", "SDS added to denature nucleosomes and residual transposase",
                      MaterialKind.CONDITION, source=handoff_source)
    exposed = graph.product("released_tagged_dna", "Tagged DNA in the SDS-treated wells",
                            MaterialKind.MOLECULAR, state=selected.state)
    graph.react("release_tagged_dna", "Denature nucleosomes and transposase before gap filling",
                StepKind.DEPROTEINIZATION, ((selected, InputRole.TEMPLATE), (sds, InputRole.CONDITION)),
                (exposed,), source=handoff_source)
    graph.declare_reviewed_scope((sorting.id, sds.id, "select_tagged_nuclei", "release_tagged_dna"),
                                 handoff_source)
    npm_stock = graph.input("npm_stock", "One addition of Nextera PCR Master Mix", MaterialKind.MOLECULAR)
    npm = graph.product("npm", "Uracil-intolerant polymerase in the same NPM stock", MaterialKind.CATALYST)
    dntps = graph.product("gap_fill_dntps", "dNTPs in the same NPM stock", MaterialKind.MOLECULAR)
    graph.react("npm_components", "Identify co-present components of the added NPM",
                StepKind.GENERIC, ((npm_stock, InputRole.TEMPLATE),), (npm, dntps),
                changes_molecule=False)
    filled=graph.product("gap_filled",gap_filled_strand().name,MaterialKind.MOLECULAR,
                         state=gap_filled_strand())
    graph.react("gap_fill","Fill the Tn5 gap until polymerase stops at dU",StepKind.EXTENSION,
                ((exposed,InputRole.TEMPLATE),(dntps,InputRole.STRUCTURAL),
                 (npm,InputRole.CATALYST)),(filled,))
    switch=graph.input("switching_oligo","A14-ME LNA adapter-switching oligo",
                       MaterialKind.OLIGO,state=tuple(switching_oligo()))
    switched=graph.product("switched",switched_strand().name,MaterialKind.MOLECULAR,
                           state=switched_strand())
    graph.react("adapter_switch","Template addition of s5: 10 adapter-switching cycles",
                StepKind.EXTENSION,
                ((filled,InputRole.TEMPLATE),(switch,InputRole.STRUCTURAL),
                 (npm,InputRole.CATALYST)),(switched,))
    triton = graph.input("triton_after_switch", "Triton-X 100 to quench residual SDS",
                         MaterialKind.CONDITION, source=handoff_source)
    quenched = graph.product("quenched_switched_dna", "Adapter-switched DNA after SDS quenching",
                             MaterialKind.MOLECULAR, state=switched.state)
    graph.react("quench_switch_mix", "Quench residual SDS after the adapter switch",
                StepKind.QUENCHING, ((switched, InputRole.TEMPLATE), (triton, InputRole.CONDITION)),
                (quenched,), changes_molecule=False, source=handoff_source)
    graph.declare_reviewed_scope((triton.id, "quench_switch_mix"), handoff_source)
    i5=graph.input("i5_primer","indexed i5 PCR primer",MaterialKind.OLIGO,
                   state=Construct(i5_pcr_primer(), name="Indexed i5 primer"))
    i7=graph.input("i7_primer","indexed i7 PCR primer",MaterialKind.OLIGO,
                   state=tuple(i7_pcr_primer()))
    q5u=graph.input("q5u","uracil-tolerant Q5U polymerase",MaterialKind.CATALYST)
    extension=first_i5_copy(quenched.state)
    copy=i5_copied_strand(extension)
    first_duplex=Scene()
    first_duplex.strand("switched strand",list(extension.template))
    first_duplex.anneal("first copy",list(copy),to="switched strand",
                       pair=("s5","copied s5"),unpaired=("P5","i5"),label=copy.name)
    copied=graph.product("i5_first_copy",copy.name,MaterialKind.MOLECULAR,
                         state=first_duplex,chemical_state=copy)
    graph.react("prime_i5","Make the i5-primed first copy within the Q5U PCR",
                StepKind.EXTENSION,
                ((quenched,InputRole.TEMPLATE),(i5,InputRole.STRUCTURAL),(q5u,InputRole.CATALYST)),
                (copied,),geometry=extension)
    final=final_library()
    library=graph.product("library",final.name,MaterialKind.LIBRARY,state=final)
    graph.react("library_pcr","Complete indexing in the same 16–18-cycle Q5U PCR",
                StepKind.PCR,
                ((copied,InputRole.TEMPLATE),(i5,InputRole.STRUCTURAL),
                 (i7,InputRole.STRUCTURAL),(q5u,InputRole.CATALYST)),(library,),
                geometry=PCRGeometry.exact(
                    copy,
                    PCRPrimer("i5 PCR primer","".join(s.top for s in i5_pcr_primer()),
                              anneal_nt=len(nx.S5)),
                    PCRPrimer("i7 PCR primer","".join(s.top for s in i7_pcr_primer()),
                              anneal_nt=len(SBS12_PARTIAL)),
                    statement="The i7 primer lands on the copied partial Read 2 arm. The paired diagram shows the duplex during continued amplification."))
    cleanup_source = source + " (s3-ATAC Library Generation, post-PCR recovery)"
    pooled_aliquot = graph.product("selected_well_aliquot", "25 µL from the representative indexed well",
                                   MaterialKind.MOLECULAR, state=library.state)
    remainder = graph.product("unpooled_well_remainder", "Remaining PCR material in the representative well",
                              MaterialKind.MOLECULAR, state=library.state)
    graph.react("allocate_pcr_pool_aliquot", "Withdraw the pool contribution from the representative PCR well",
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (pooled_aliquot, remainder),
                changes_molecule=False, source=cleanup_source)
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 "Residual volume remains outside the reported pool; later fate unassigned."))
    peers = graph.input("other_pcr_wells", "Independent 25 µL contributions from the other indexed PCR wells",
                        MaterialKind.MOLECULAR, source=cleanup_source)
    pool = graph.product("pooled_wells", "25 µL per PCR well pooled for the column",
                         MaterialKind.MOLECULAR, state=library.state)
    graph.react("pool_wells", "Combine selected volumes from the indexed wells",
                StepKind.POOL, ((pooled_aliquot,InputRole.TEMPLATE),(peers,InputRole.TEMPLATE)),
                (pool,), changes_molecule=False, source=cleanup_source)
    recovered = pool
    for key, reagent, label in (
        ("column", "QIAquick PCR purification column", "Recover the 50 µL pooled column eluate"),
        ("spri", "1× SPRIselect cleanup and two ethanol washes", "Transfer the retained Library SPRI eluate"),
    ):
        supply = graph.input(key + "_cleanup_reagent", reagent, MaterialKind.SELECTION)
        kept = graph.product(key + "_eluate", label, MaterialKind.LIBRARY, state=recovered.state)
        rejected = graph.product(key + "_excluded", "Excluded cleanup fractions", MaterialKind.WASTE)
        graph.react(key + "_cleanup", label, StepKind.CLEANUP,
                    ((recovered,InputRole.TEMPLATE),(supply,InputRole.SELECTION)),
                    (kept,rejected), changes_molecule=False, source=cleanup_source)
        graph.discard(rejected, "Excluded by the stated physical cleanup.")
        graph.declare_reviewed_scope((supply.id, key + "_cleanup", kept.id), cleanup_source)
        recovered = kept
    qc = graph.product("final_qc", "Qubit concentration aliquot", MaterialKind.QC,
                       state=recovered.state)
    reserve = graph.product("retained_library", "Sequencing library retained after Qubit sampling",
                            MaterialKind.LIBRARY, state=recovered.state)
    graph.react("allocate_qc", "Withdraw a Qubit sample and retain the sequencing library",
                StepKind.SPLIT, ((recovered, InputRole.TEMPLATE),), (qc, reserve),
                changes_molecule=False, source=cleanup_source)
    qubit = graph.input("qubit_assay", "Qubit dsDNA High Sensitivity assay", MaterialKind.CONDITION)
    measured = graph.product("qubit_result", "Measured library DNA concentration", MaterialKind.CONDITION)
    spent = graph.product("qubit_sample_measured", "Assayed Qubit fraction", MaterialKind.QC)
    graph.react("measure_qubit", "Measure the DNA concentration in the separate aliquot",
                StepKind.GENERIC, ((qc, InputRole.TEMPLATE), (qubit, InputRole.CONDITION)),
                (spent, measured), changes_molecule=False, source=cleanup_source)
    graph.mark_terminal(Terminal(spent.id, Disposition.QC, "Independent analytical fraction."))
    sizing = graph.product("tapestation_sample", "Library aliquot for TapeStation sizing", MaterialKind.QC)
    stock = graph.product("library_after_sizing_allocation", "Library retained for sequencing dilution",
                          MaterialKind.LIBRARY, state=reserve.state)
    graph.react("allocate_sizing", "Prepare a sizing aliquot at the reported 2 ng/µL",
                StepKind.SPLIT, ((reserve, InputRole.TEMPLATE), (measured, InputRole.CONDITION)),
                (stock, sizing), changes_molecule=False, source=cleanup_source)
    tape = graph.input("tapestation_assay", "Agilent TapeStation 4150 D5000", MaterialKind.CONDITION)
    sized = graph.product("tapestation_result", "Measured library size distribution", MaterialKind.QC)
    in_window = graph.product("library_concentration_window", "Molar concentration in the 100–1,000 bp window",
                              MaterialKind.CONDITION)
    graph.react("measure_sizing", "Measure fragment sizes and the concentration in the source window",
                StepKind.GENERIC, ((sizing, InputRole.TEMPLATE), (tape, InputRole.CONDITION)),
                (sized, in_window), changes_molecule=False, source=cleanup_source)
    graph.mark_terminal(Terminal(sized.id, Disposition.QC, "Independent analytical fraction."))
    ready = graph.product("sequencing_stock", "Retained s3-ATAC library diluted to 1 nM for sequencing",
                          MaterialKind.LIBRARY, state=stock.state)
    graph.react("dilute_for_sequencing", "Dilute the retained sequencing stock using the size-window concentration",
                StepKind.GENERIC, ((stock, InputRole.TEMPLATE), (in_window, InputRole.CONDITION)),
                (ready,), changes_molecule=False, source=cleanup_source)
    graph.declare_reviewed_scope((
        peers.id, "allocate_pcr_pool_aliquot", "pool_wells", "allocate_qc", qubit.id, "measure_qubit", "allocate_sizing",
        tape.id, "measure_sizing", "dilute_for_sequencing", ready.id,
    ), cleanup_source)
    lengths={"Read 1":85,"Index 1 (i7)":10,"Index 2 (i5)":10,"Read 2":85}
    run_source = 'Published s3-ATAC library generation, PMC8678206 JATS line 128'
    platform = graph.input("sequencing_platform", 'Illumina NextSeq 500 or selected NovaSeq S2 flowcell',
                           MaterialKind.CONDITION, source=run_source)
    submitted = graph.product("submitted_library", "Physically retained library submitted for acquisition",
                              MaterialKind.LIBRARY, state=ready.state)
    graph.react("submit_library", 'Submit the diluted s3-ATAC library with the reported read and index cycle mask',
                StepKind.GENERIC, ((ready, InputRole.TEMPLATE), (platform, InputRole.CONDITION)),
                (submitted,), changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope((platform.id, "submit_library", submitted.id), run_source)
    graph.sequence(submitted,SequencingPlan(
        library=final,primers=SEQ_PRIMERS,acquired_roles=tuple(lengths),read_lengths=lengths,
        read_uses={"Read 1":"include","Index 1 (i7)":"extract",
                   "Index 2 (i5)":"extract","Read 2":"extract_then_include"},
        limitation="The paper uses the same 85/10/10/85 mask on the NextSeq 500 and "
                   "selected NovaSeq S2 runs. The beginning of Read 2 carries "
                   "an inline barcode and are extracted before genomic alignment."))
    graph.declare_reviewed_scope((
        "nuclei","indexed_transposome","tn5","tagment","npm_stock","npm_components","npm","gap_fill_dntps",
        "gap_fill","switching_oligo","adapter_switch","i5_primer","i7_primer",
        "q5u","prime_i5","library_pcr","library"),source)
    return graph.require_publishable()
