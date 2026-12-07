"""Molecular construct model for s3-WGS (Mulqueen et al., 2021)."""
from __future__ import annotations

from dataclasses import replace

import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, feature, revcomp
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (Disposition, Terminal, InputRole,MaterialKind,ProtocolGraph,SequencingPlan,StepKind)


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    return Segment(name=name, top=top, tag=tag, **kw)


# Supplementary Tables 2--5.  One representative well/index combination is used in
# drawings; the variable regions are explicitly tagged as barcodes.
SBS12_PARTIAL = il.TRUSEQ_READ2[-18:]
TN5_INDEX = "GAACCGCG"                 # SBS12_18_UME_sci_1
I7_PRIMER_INDEX = "TCGCCTTA"           # PCR_i7_P7.S701, as carried in the oligo
I7_READ = revcomp(I7_PRIMER_INDEX)       # S701 / N701 bases reported by the sequencer
I5_INDEX = "CCTTAAGA"                   # PCR_A_i5_A, as carried in the oligo
DU = "U"

A14_LNA_BASES = nx.ADAPTOR_S5
A14_LNA_POSITIONS = (23, 25, 27, 29, 31, 33)  # one-based, as printed with + bases


def tn5_transfer_segments() -> list[Segment]:
    """Transferred strand of one indexed, U-containing Tn5 adaptor."""
    return [
        seg("partial TruSeq Read 2", SBS12_PARTIAL, "r2"),
        seg("Tn5 barcode", TN5_INDEX, "cbc"),
        seg("dU", DU, "w1", placeholder=True, bottom="A"),
        seg("mosaic end", nx.ME, "me"),
    ]


def switching_oligo_segments() -> list[Segment]:
    return [seg("s5", nx.S5, "s5"), seg("LNA mosaic end", nx.ME, "me")]


def pre_switch_strand(insert_nt: int = 28) -> Construct:
    """One gap-filled strand: polymerase stopped immediately before dU."""
    return Construct([
        *tn5_transfer_segments(),
        seg("genomic insert", "X" * insert_nt, placeholder=True),
        seg("copied mosaic end", revcomp(nx.ME), "me"),
    ], name="gap-filled s3 strand")


def switched_strand(insert_nt: int = 28) -> Construct:
    """The same strand after A14-LNA-ME has templated addition of s5'."""
    return Construct([
        *pre_switch_strand(insert_nt),
        seg("copied s5", revcomp(nx.S5), "s5"),
    ], name="adapter-switched s3 strand")


def i7_pcr_primer() -> str:
    return il.P7 + I7_PRIMER_INDEX + il.TRUSEQ_READ2


def i5_pcr_primer() -> str:
    return nx.n5xx_primer(I5_INDEX)


def final_library(insert_nt: int = 28) -> Construct:
    """Final duplex represented by its P5-to-P7' strand (5' to 3')."""
    lib = Construct([
        seg("P5", il.P5, "p5"),
        seg("i5", I5_INDEX, "cbc",
            feature=feature("cell_i5", "cell_barcode", "combinatorial", group="cell_id", part="i5")),
        seg("s5", nx.S5, "s5"),
        seg("mosaic end", nx.ME, "me"),
        seg("genomic insert", "X" * insert_nt, placeholder=True),
        seg("opposite mosaic end", nx.ME_RC, "me"),
        seg("copied dU", "A", "w1"),
        seg("Tn5 barcode, read orientation", revcomp(TN5_INDEX), "cbc",
            feature=feature("cell_tn5", "cell_barcode", "combinatorial", group="cell_id", part="Tn5")),
        seg("TruSeq Read 2 reverse complement", revcomp(il.TRUSEQ_READ2), "r2"),
        seg("i7", I7_READ, "cbc",
            feature=feature("cell_i7", "cell_barcode", "combinatorial", group="cell_id", part="i7")),
        seg("P7 reverse complement", il.P7_RC, "p7"),
    ], name="s3-WGS sequencing library")
    problems = sp.verify(lib, SEQ_PRIMERS)
    if problems:
        raise ValueError("invalid final s3-WGS construct: " + "; ".join(problems))
    return lib


SEQ_PRIMERS = [
    sp.NEXTERA["R1"],
    sp.TRUSEQ["I1"],
    sp.NEXTERA["I2"],
    sp.TRUSEQ["R2"],
]
READ_LENGTHS = {"Read 1":85,"Index 1 (i7)":10,"Index 2 (i5)":10,"Read 2":85}


def protocol_graph() -> ProtocolGraph:
    source="Defining source: https://doi.org/10.1038/s41587-021-00962-z"
    graph=ProtocolGraph("s3-WGS",authority=source)
    genome=graph.input("nuclei","permeabilized single-cell genomic DNA",
                       MaterialKind.BIOLOGICAL,primary=True)
    transposome=graph.input("indexed_transposome","indexed U-ME transposome",
                            MaterialKind.ADAPTER,state=tuple(tn5_transfer_segments()))
    tn5=graph.input("tn5","Tn5 transposase",MaterialKind.CATALYST)
    tagged=graph.product("tagmented_fragments","symmetrically U-ME-tagmented genomic fragments",
                         MaterialKind.MOLECULAR)
    waste=graph.product("tagment_waste","candidate non-library tagmentation products",MaterialKind.MOLECULAR)
    graph.react("tagment","Tagment each first-round well with one indexed U-ME transposome",
                StepKind.TAGMENTATION,
                ((genome,InputRole.TEMPLATE),(transposome,InputRole.STRUCTURAL),
                 (tn5,InputRole.CATALYST)),(tagged,waste))
    graph.mark_terminal(Terminal(waste.id,Disposition.UNRESOLVED,"Candidate insertion products and their physical recovery remain unresolved."))
    npm = graph.input("nextera_pcr_mix", "Nextera XT NPM added for gap fill",
                      MaterialKind.CATALYST)
    carried_npm = graph.product("carried_nextera_pcr_mix",
                                "NPM carried from gap fill into adapter switching",
                                MaterialKind.CATALYST)
    filled=graph.product("gap_filled",pre_switch_strand().name,MaterialKind.MOLECULAR,
                         state=pre_switch_strand())
    graph.react("gap_fill","Fill the Tn5 gap until polymerase stops at dU",StepKind.EXTENSION,
                ((tagged,InputRole.TEMPLATE),(npm,InputRole.CATALYST)),(filled,carried_npm))
    switch=graph.input("switching_oligo","A14-LNA-ME adapter-switching oligo",
                       MaterialKind.OLIGO,state=tuple(switching_oligo_segments()))
    switched=graph.product("switched",switched_strand().name,MaterialKind.MOLECULAR,
                           state=switched_strand())
    graph.react("adapter_switch","Template addition of s5: 10 adapter-switching cycles",
                StepKind.EXTENSION,
                ((filled,InputRole.TEMPLATE),(switch,InputRole.STRUCTURAL),
                 (carried_npm,InputRole.CATALYST)),(switched,))
    forward = Construct([
        seg("P5", il.P5, "p5"),
        seg("i5", I5_INDEX, "cbc", feature=feature(
            "cell_i5", "cell_barcode", "combinatorial", group="cell_id", part="i5")),
        seg("s5", nx.S5, "s5"),
    ], name="Indexed i5 primer")
    i5=graph.input("i5_primer","indexed i5 PCR primer",MaterialKind.OLIGO,state=forward)
    i7=graph.input("i7_primer","indexed i7 PCR primer",MaterialKind.OLIGO,
                   state=Construct([seg("Indexed i7 primer", i7_pcr_primer())]))
    q5u=graph.input("q5u","uracil-tolerant Q5U polymerase",MaterialKind.CATALYST)
    extension = PrimerExtension(
        switched.state, forward, len(nx.S5),
        "Published Supplementary Table 1 specifies that i5 primes first and Q5U copies across dU.")
    copy = Construct([
        replace(part, name="base copied opposite dU", placeholder=False)
        if part.bottom == DU else part
        for part in extension.product()
    ], name="First i5-primed copy with a new i7 binding site")
    first_duplex = Scene()
    first_duplex.strand("switched strand", list(switched.state))
    first_duplex.anneal("first copy", list(copy), to="switched strand",
                        pair=("s5", "copied s5"), unpaired=("P5", "i5"))
    copied = graph.product("i5_first_copy", copy.name, MaterialKind.MOLECULAR,
                           state=first_duplex, chemical_state=copy)
    carried_i5 = graph.product("carried_i5_primer", "i5 primer remaining in the PCR",
                               MaterialKind.OLIGO, state=i5.state)
    carried_i7 = graph.product("carried_i7_primer", "i7 primer already present in the PCR",
                               MaterialKind.OLIGO, state=i7.state)
    carried_q5u = graph.product("carried_q5u", "Q5U polymerase carried in the same PCR",
                                MaterialKind.CATALYST)
    graph.react("prime_i5", "Make the i5-primed copy within the Q5U PCR", StepKind.EXTENSION,
                ((switched, InputRole.TEMPLATE), (i5, InputRole.STRUCTURAL),
                 (i7, InputRole.STRUCTURAL), (q5u, InputRole.CATALYST)),
                (copied, carried_i5, carried_i7, carried_q5u), geometry=extension)
    final=final_library()
    amplified=graph.product("amplified", "Indexed PCR reaction", MaterialKind.MOLECULAR, state=final)
    graph.react("library_pcr","Complete flow-cell adapters: 13–15 Q5U PCR cycles",
                StepKind.PCR,
                ((copied,InputRole.TEMPLATE),(carried_i5,InputRole.STRUCTURAL),
                 (carried_i7,InputRole.STRUCTURAL),(carried_q5u,InputRole.CATALYST)),(amplified,),
                geometry=PCRGeometry.exact(
                    copy, PCRPrimer("i5 PCR primer", i5_pcr_primer(), anneal_nt=len(nx.S5)),
                    PCRPrimer("i7 PCR primer", i7_pcr_primer(), anneal_nt=len(SBS12_PARTIAL)),
                    statement="The copied partial Read 2 arm supplies the i7 contact within the same Q5U PCR."))
    workup_source = (source + "; Methods, s3-WGS Library Generation, directing the reader to "
                     "the previously described s3-ATAC library workup.")
    column = graph.input("pcr_purification_column", "QIAquick PCR purification column",
                         MaterialKind.SELECTION, source=workup_source)
    column_eluate = graph.product("pcr_column_eluate", "Pooled indexed DNA in the column eluate",
                                  MaterialKind.MOLECULAR, state=final)
    column_waste = graph.product("pcr_column_waste", "Excluded column fractions", MaterialKind.WASTE)
    graph.react("pool_and_clean_pcr", "Pool amplified wells and recover DNA from the column",
                StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (column, InputRole.SELECTION)),
                (column_eluate, column_waste), changes_molecule=False, source=workup_source)
    graph.discard(column_waste, "Fractions outside the retained column eluate.")
    selection = graph.input("cleanup_selection", "Mag-Bind TotalPure NGS SPRI beads",
                            MaterialKind.SELECTION, source=workup_source)
    library=graph.product("library",final.name,MaterialKind.LIBRARY,state=final)
    excluded = graph.product("cleanup_excluded", "Excluded SPRI fractions",
                             MaterialKind.WASTE)
    graph.react("cleanup_library", "Size-select the column eluate and recover DNA from the beads",
                StepKind.SELECTION,
                ((column_eluate, InputRole.TEMPLATE), (selection, InputRole.SELECTION)),
                (library, excluded), changes_molecule=False, source=workup_source)
    graph.discard(excluded, "The initial supernatant, washes and beads are outside the final eluate.")
    graph.sequence(library,SequencingPlan(
        library=library.state,primers=tuple(SEQ_PRIMERS),
        acquired_roles=("Read 1","Index 1 (i7)","Index 2 (i5)","Read 2"),
        read_lengths=READ_LENGTHS,
        read_uses={"Read 1":"include","Index 1 (i7)":"extract",
                   "Index 2 (i5)":"extract","Read 2":"extract_then_include"}))
    graph.declare_reviewed_scope((
        "nuclei","indexed_transposome","tn5","tagment","nextera_pcr_mix",
        "gap_fill","switching_oligo","adapter_switch","i5_primer",
        "i7_primer","q5u","prime_i5","library_pcr"),source)
    graph.declare_reviewed_scope((
        "pcr_purification_column", "pool_and_clean_pcr", "pcr_column_eluate",
        "cleanup_selection", "cleanup_library", "library"), workup_source)
    return graph.require_publishable()
