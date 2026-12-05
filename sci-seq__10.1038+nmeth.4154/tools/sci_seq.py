"""Vitak et al. 2017 SCI-seq four-index library geometry."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import illumina as il
import nextera as nx
import seqprimers as sp
from batch_ngs import seg
from chemdraw import Construct, Row, Scene, feature, revcomp
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind)

TITLE = "SCI-seq — single-cell combinatorial-indexed genome sequencing"
NOTES = "01_sci-seq.html"
SOURCE = ('Defining paper: <a href="https://doi.org/10.1038/nmeth.4154">Vitak et al., '
          '<i>Nature Methods</i> (2017)</a>; inherited indexed-transposome oligos: '
          '<a href="https://doi.org/10.1038/ng.3119">Amini et al. (2014)</a>.')
SUMMARY = ("Nucleosome-depleted nuclei receive a first bipartite barcode during indexed "
           "transposition, are pooled and resorted, then receive a second bipartite barcode "
           "during PCR. The four index components identify one nucleus.")
CAVEAT = "Representative index bases are placeholders; all constant connector and primer bases are source-transcribed."

# Vitak Supplementary Protocol Tables 1 and 3 print these complexes and primers;
# the same chemistry was introduced by Amini et al.
C15 = "GCGATCGAGGACGGC"
D15 = "CACCGTCTCCGCCTC"
CONNECTOR_A = "TCCACGC"
CONNECTOR_B = "CTGTCCCTGTCC"
R1_SEQ = C15 + nx.ME
R2_SEQ = D15 + nx.ME
I1_SEQ = nx.ME_RC + revcomp(D15)
I2_SEQ = nx.ME_RC + revcomp(C15)

FINAL_LIBRARY = Construct([
    seg("P5", il.P5, "p5"),
    seg("PCR i5", "J" * 10, "cbc", placeholder=True,
        feature=feature("cell_pcr_i5", "cell_barcode", "combinatorial", group="cell_id", part="PCR i5")),
    seg("S5", nx.S5, "s5"), seg("A connector", CONNECTOR_A, "me"),
    seg("transposase i5", "K" * 8, "cbc", placeholder=True,
        feature=feature("cell_tn5_i5", "cell_barcode", "combinatorial", group="cell_id", part="transposase i5")),
    seg("C15", C15, "me"), seg("left mosaic end", nx.ME, "me"),
    seg("genomic DNA", "X" * 38, placeholder=True),
    seg("right mosaic end reverse complement", nx.ME_RC, "me"),
    seg("D15 reverse complement", revcomp(D15), "me"),
    seg("transposase i7 reverse complement", "L" * 8, "cbc", placeholder=True,
        feature=feature("cell_tn5_i7", "cell_barcode", "combinatorial", group="cell_id", part="transposase i7")),
    seg("B connector reverse complement", revcomp(CONNECTOR_B), "me"),
    seg("S7 reverse complement", nx.S7_RC, "s7"),
    seg("PCR i7 reverse complement", "I" * 10, "cbc", placeholder=True,
        feature=feature("cell_pcr_i7", "cell_barcode", "combinatorial", group="cell_id", part="PCR i7")),
    seg("P7 reverse complement", il.P7_RC, "p7"),
], name="quad-index SCI-seq library")

# The gap-extended duplex carries only the transferred Tn5 handles at its ends.
GAP_EXTENDED = Construct(FINAL_LIBRARY.segments[2:-2],
                         name="Gap-extended Tn5-tagged SCI-seq duplex")
PCR_I5 = Construct([
    FINAL_LIBRARY.segments[0],
    seg("PCR i5", "N" * 10, "cbc", placeholder=True,
        feature=FINAL_LIBRARY.segments[1].feature),
    FINAL_LIBRARY.segments[2],
], name="10-base PCR-well i5 primer family")
PCR_I7 = Construct([
    seg("P7", il.P7, "p7"),
    seg("PCR i7", "N" * 10, "cbc", placeholder=True,
        feature=FINAL_LIBRARY.segments[-2].feature),
    seg("S7", nx.S7, "s7"),
], name="10-base PCR-well i7 primer family")

SEQ_PRIMERS = (
    sp.custom("Read 1", "SCI-seq Read 1", R1_SEQ, "Vitak et al. 2017 Supplementary Protocol Table 3"),
    sp.custom("Index 1 (i7)", "SCI-seq Index 1", I1_SEQ, "Vitak et al. 2017 Supplementary Protocol Table 3"),
    sp.custom("Index 2 (i5)", "SCI-seq Index 2", I2_SEQ,
              "Vitak et al. 2017 Supplementary Protocol Table 3"),
    sp.custom("Read 2", "SCI-seq Read 2", R2_SEQ, "Vitak et al. 2017 Supplementary Protocol Table 3"),
)
if problems := sp.verify(FINAL_LIBRARY, SEQ_PRIMERS):
    raise ValueError("SCI-seq final library: " + "; ".join(problems))

FINAL_CAPTION = ("One productive heterologous molecule. Each index read acquires an 8-base "
                 "transposase index, skips constant connector bases, then acquires a 10-base PCR index.")
SEQUENCING_INTRO = ("The custom recipe is R1 50 cycles; I1 8 imaged, 27 dark, 10 imaged; "
                    "I2 8 imaged, 21 dark, 10 imaged; R2 50 cycles.")


def tagged_scene() -> Scene:
    con = Construct(FINAL_LIBRARY.segments[3:12], name="indexed transposition product")
    sc = Scene.duplex(list(con), label="inside one intact nucleus")
    sc.junction("top", "left mosaic end", "genomic DNA", "Tn5 transfer")
    sc.junction("top", "genomic DNA", "right mosaic end reverse complement", "Tn5 transfer")
    sc.labels("top")
    return sc


def sections():
    return [
        ("Expose genomic DNA while retaining nuclei", [
            Row(chunks=[("intact nucleus: histone-bound DNA -> LAND or crosslink/SDS nucleosome depletion", None, False)]),
        ], "Removing nucleosomes makes transposition genome-wide rather than accessibility-biased."),
        ("Indexed transposition in 96 wells", tagged_scene().rows(),
         "Each well supplies one i5/i7 transposome combination; ** marks the two Tn5-transfer boundaries."),
        ("Pool and resort nuclei", [
            Row(chunks=[("96 transposition wells -> pool -> FANS: 22 nuclei into each PCR well", None, False)]),
        ], "The nucleus keeps its first index pair while redistribution creates the second combinatorial dimension."),
        ("Add the PCR-well index pair", [
            Row(chunks=[("72 °C gap extension -> real-time PCR with one 10-base i5 and one 10-base i7", "cbc", False)]),
        ], "One cell is identified by transposase i5 + transposase i7 + PCR i5 + PCR i7."),
    ]


def protocol_graph():
    graph=ProtocolGraph(TITLE,authority=SOURCE)
    nuclei=graph.input("nuclei","intact nuclei",MaterialKind.BIOLOGICAL,primary=True)
    depletion=graph.input("depletion_condition","LAND or crosslink/SDS nucleosome depletion",
                           MaterialKind.CONDITION)
    depleted=graph.product("depleted","nucleosome-depleted intact nuclei",
                           MaterialKind.BIOLOGICAL)
    graph.react("deplete_nucleosomes","Expose genomic DNA while retaining nuclei",
                StepKind.GENERIC,
                ((nuclei,InputRole.TEMPLATE),(depletion,InputRole.CONDITION)),
                (depleted,),changes_molecule=False)
    transposome=graph.input("indexed_transposome","well-indexed i5/i7 Tn5 transposomes",
                            MaterialKind.ADAPTER)
    tn5=graph.input("tn5","Tn5 transposase",MaterialKind.CATALYST)
    tagged=graph.product("tagged","indexed transposition products in intact nuclei",
                         MaterialKind.MOLECULAR,state=tagged_scene())
    tagment_waste=graph.product("tagment_waste","candidate non-library transposition products",
                                MaterialKind.MOLECULAR)
    graph.react("tagment","Install first bipartite indexes: 55°C tagmentation for15min",
                StepKind.TAGMENTATION,
                ((depleted,InputRole.TEMPLATE),(transposome,InputRole.STRUCTURAL),
                 (tn5,InputRole.CATALYST)),(tagged,tagment_waste))
    graph.mark_terminal(Terminal(tagment_waste.id,Disposition.UNRESOLVED,"Candidate transposition outcomes are not a demonstrated physical discarded fraction."))
    sorting=graph.input("sorting_rule","FANS redistribution of 22 nuclei per PCR well",
                        MaterialKind.SELECTION)
    resorted=graph.product("resorted","pooled and resorted indexed nuclei",
                           MaterialKind.MOLECULAR)
    excluded=graph.product("excluded","nuclei excluded during sorting",MaterialKind.WASTE)
    graph.react("resort","Pool and resort22 nuclei per PCR well",StepKind.SAMPLING,
                ((tagged,InputRole.TEMPLATE),(sorting,InputRole.SELECTION)),
                (resorted,excluded),changes_molecule=False)
    graph.discard(excluded,"nuclei outside the sorted PCR-well allocation are not processed")
    fill=graph.input("gap_polymerase","Tn5 gap-extension polymerase",MaterialKind.CATALYST)
    extended=graph.product("extended","gap-extended indexed fragments",MaterialKind.MOLECULAR,
                           state=GAP_EXTENDED)
    graph.react("gap_extend","Extend the transposase-created gaps",StepKind.EXTENSION,
                ((resorted,InputRole.TEMPLATE),(fill,InputRole.CATALYST)),(extended,))
    i5=graph.input("pcr_i5",PCR_I5.name,MaterialKind.OLIGO,state=PCR_I5,
                   source="Vitak Supplementary Protocol Table 2")
    i7=graph.input("pcr_i7",PCR_I7.name,MaterialKind.OLIGO,state=PCR_I7,
                   source="Vitak Supplementary Protocol Table 2")
    geometry=PCRGeometry.exact(
        GAP_EXTENDED,
        PCRPrimer("PCR-well i5 primer", PCR_I5.top(), len(nx.S5)),
        PCRPrimer("PCR-well i7 primer", PCR_I7.top(), len(nx.S7)),
        statement="Vitak Supplementary Protocol Tables 1 and 2 give the transferred "
                  "Tn5 ends and indexed PCR primer families. The 3′ s5 and s7 blocks anneal "
                  "to the gap-extended duplex. Index and flow-cell blocks are 5′ primer tails.")
    polymerase=graph.input("pcr_polymerase","real-time library PCR polymerase",
                           MaterialKind.CATALYST)
    library=graph.product("library",FINAL_LIBRARY.name,MaterialKind.LIBRARY,
                          state=FINAL_LIBRARY)
    graph.react("library_pcr","Add second PCR-well indexes: 15–20 cycles monitored in real time",
                StepKind.PCR,
                ((extended,InputRole.TEMPLATE),(i5,InputRole.STRUCTURAL),
                 (i7,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST)),
                (library,),geometry=geometry)
    finishing_source = SOURCE + " Online Methods, combinatorial indexing"
    other_wells = graph.input(
        "other_pcr_wells", "Indexed PCR products from the other wells", MaterialKind.LIBRARY)
    pooled = graph.product("pooled_pcr_library", "Pool of indexed PCR aliquots",
                           MaterialKind.LIBRARY, state=FINAL_LIBRARY)
    graph.react("pool_pcr_library", "Pool 5 µL from each PCR well", StepKind.POOL,
                ((library, InputRole.TEMPLATE), (other_wells, InputRole.TEMPLATE)),
                (pooled,), changes_molecule=False)
    column = graph.input("qiagen_column", "QIAquick PCR Purification column (Qiagen 28104)",
                         MaterialKind.SELECTION)
    eluate = graph.product("library_eluate", "Purified indexed library in EB",
                           MaterialKind.LIBRARY, state=FINAL_LIBRARY)
    removed = graph.product("column_removed", "Material removed by column purification",
                            MaterialKind.WASTE)
    graph.react("purify_pcr_pool", "Purify on the QIAquick column and elute in 30 µL EB",
                StepKind.CLEANUP, ((pooled, InputRole.TEMPLATE), (column, InputRole.SELECTION)),
                (eluate, removed), changes_molecule=False)
    graph.discard(removed, "Column purification removes material from the sequencing pool.")
    graph.declare_reviewed_scope(
        (other_wells.id, "pool_pcr_library", column.id, "purify_pcr_pool", eluate.id),
        finishing_source)
    graph.sequence(eluate, SequencingPlan(library=FINAL_LIBRARY, primers=tuple(SEQ_PRIMERS)))
    graph.declare_reviewed_scope((
        "nuclei","depletion_condition","deplete_nucleosomes","indexed_transposome",
        "tn5","tagment","sorting_rule","resort","gap_polymerase","gap_extend",
        "pcr_i5","pcr_i7","pcr_polymerase","library_pcr","library"),SOURCE)
    return graph.require_publishable()
