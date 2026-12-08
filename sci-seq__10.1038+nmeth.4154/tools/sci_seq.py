"""Vitak et al. 2017 SCI-seq four-index library geometry."""
from __future__ import annotations
from dataclasses import replace
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import illumina as il
import nextera as nx
import seqprimers as sp
from assembly_geometry import pcr_product
from batch_ngs import seg
from chemdraw import Construct, Row, Scene, feature, revcomp
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind, MolecularRelation)

TITLE = "SCI-seq — single-cell combinatorial-indexed genome sequencing"
NOTES = "01_sci-seq.html"
SOURCE = ('Defining paper: <a href="https://doi.org/10.1038/nmeth.4154">Vitak et al., '
          '<i>Nature Methods</i> (2017)</a>; inherited indexed-transposome oligos: '
          '<a href="https://doi.org/10.1038/ng.3119">Amini et al. (2014)</a>.')
SUMMARY = ("The walkthrough starts with indexed transposition products in intact nuclei. "
           "Tn5 introduced the first pair of barcodes. PCR adds the second pair after "
           "pooling and resorting. Two 50-cycle genomic reads flank the custom indexed "
           "recipe. Each index starts with eight imaged Tn5 barcode bases, advances "
           "through a fixed dark interval, and resumes for ten imaged PCR barcode bases.")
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
    seg("PCR i5", "N" * 10, "cbc", placeholder=True,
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
    seg("PCR i7 reverse complement", "N" * 10, "cbc", placeholder=True,
        feature=feature("cell_pcr_i7", "cell_barcode", "combinatorial", group="cell_id", part="PCR i7")),
    seg("P7 reverse complement", il.P7_RC, "p7"),
], name="quad-index SCI-seq library")

# The gap-extended duplex carries only the transferred Tn5 handles at its ends.
GAP_EXTENDED = Construct(FINAL_LIBRARY.segments[2:-2],
                         name="Gap-extended Tn5-tagged SCI-seq duplex")
PCR_I5 = Construct([
    FINAL_LIBRARY.segments[0],
    FINAL_LIBRARY.segments[1],
    FINAL_LIBRARY.segments[2],
], name="10-base PCR-well i5 primer family")
PCR_I7 = Construct([
    seg("P7", il.P7, "p7"),
    seg("PCR i7", revcomp(FINAL_LIBRARY.segments[-2].top), "cbc", placeholder=True,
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

SHOW_READ_CONTENT = False
READ_SPECS = (
    sp.read_spec("Read 1", 50, "Genomic DNA from cycle 1", "include"),
    sp.read_spec("Index 1 (i7)", "8 + 27 dark + 10",
                 "Tn5 i7 at instrument cycles 1–8; PCR i7 at 36–45", "demultiplex"),
    sp.read_spec("Index 2 (i5)", "8 + 21 dark + 10",
                 "Tn5 i5 at instrument cycles 1–8; PCR i5 at 30–39", "demultiplex"),
    sp.read_spec("Read 2", 50, "Opposite genomic DNA strand from cycle 1", "include"),
)
READ_SPECS_NOTE = ("The two index strings each contain 18 imaged bases. "
                   "Dark intervals traverse fixed connector and adapter sequence, "
                   "which is omitted from the deposited index strings.")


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
    graph.react("tagment","Install the first pair of indexes by tagmentation (55 °C, 15 min)",
                StepKind.TAGMENTATION,
                ((depleted,InputRole.TEMPLATE),(transposome,InputRole.STRUCTURAL),
                 (tn5,InputRole.CATALYST)),(tagged,tagment_waste))
    graph.mark_terminal(Terminal(tagment_waste.id,Disposition.UNRESOLVED,"Candidate transposition outcomes are not a demonstrated physical discarded fraction."))
    sorting=graph.input("sorting_rule","FANS redistribution of 22 nuclei per PCR well",
                        MaterialKind.SELECTION)
    resorted=graph.product("resorted","pooled and resorted indexed nuclei",
                           MaterialKind.MOLECULAR,state=tagged.state)
    excluded=graph.product("excluded","nuclei excluded during sorting",MaterialKind.WASTE)
    graph.react("resort","Pool nuclei and sort 22 into each PCR well",StepKind.SAMPLING,
                ((tagged,InputRole.TEMPLATE),(sorting,InputRole.SELECTION)),
                (resorted,excluded),changes_molecule=False)
    graph.discard(excluded,"nuclei outside the sorted PCR-well allocation are not processed")
    pcr_source = SOURCE + " Online Methods, combinatorial indexing"
    i5 = graph.input("pcr_i5", PCR_I5.name, MaterialKind.OLIGO, state=PCR_I5,
                     source="Vitak Supplementary Protocol Table 2")
    i7 = graph.input("pcr_i7", PCR_I7.name, MaterialKind.OLIGO, state=PCR_I7,
                     source="Vitak Supplementary Protocol Table 2")
    mix = graph.input("gap_polymerase", "Nextera PCR Master Mix from kit FC-121-1031",
                      MaterialKind.CATALYST, source=pcr_source)
    sybr = graph.input("library_pcr_sybr", "SYBR Green, FMC BioProducts 50513",
                       MaterialKind.CONDITION, source=pcr_source)
    # Keep both transposase barcode features from the sorted fragment class.
    # The reference's outer S5/S7 intervals become represented after extension.
    extended_reference = Construct([
        GAP_EXTENDED.get("S5"),
        *resorted.state.strands["top"].segs,
        GAP_EXTENDED.get("S7 reverse complement"),
    ], name=GAP_EXTENDED.name)
    extended = graph.product("extended", "Gap-extended indexed fragments",
                              MaterialKind.MOLECULAR, state=extended_reference)
    components = (
        (i5, InputRole.STRUCTURAL), (i7, InputRole.STRUCTURAL),
        (mix, InputRole.CATALYST), (sybr, InputRole.CONDITION),
    )
    retained = tuple(
        (graph.product("after_hold_" + material.id, material.label + " in the same PCR well",
                       material.kind, state=material.state), role)
        for material, role in components
    )
    graph.react("gap_extend", "Extend the tagged ends during the opening 72 °C PCR hold",
                StepKind.EXTENSION, ((resorted, InputRole.TEMPLATE), *components),
                (extended, *(material for material, _ in retained)), source=pcr_source)
    geometry = PCRGeometry.exact(
        extended.state,
        PCRPrimer("PCR-well i5 primer", PCR_I5.top(), len(nx.S5)),
        PCRPrimer("PCR-well i7 primer", PCR_I7.top(), len(nx.S7)),
        statement="Vitak Supplementary Protocol Tables 1 and 2 give the transferred "
                  "Tn5 ends and indexed PCR primer families. The 3′ s5 and s7 blocks anneal "
                  "to the gap-extended duplex. Index and flow-cell blocks are 5′ primer tails.")
    copied = pcr_product(geometry, PCR_I5, PCR_I7, name=FINAL_LIBRARY.name,
                         whole_placeholders=True)
    indexed = Construct([
        replace(part, top=part.top.upper()) if part.placeholder else part for part in copied
    ], name=copied.name)
    library=graph.product("library",indexed.name,MaterialKind.LIBRARY,state=indexed)
    graph.react("library_pcr","Add second PCR-well indexes: 15–20 cycles monitored in real time",
                StepKind.PCR,
                ((extended,InputRole.TEMPLATE), *retained),
                (library,),geometry=geometry,relations=(MolecularRelation.PCR_PRODUCT,))
    graph.declare_reviewed_scope(("gap_extend", mix.id, sybr.id,
                                  *(material.id for material, _ in retained)), pcr_source)
    finishing_source = pcr_source
    other_wells = graph.input(
        "other_pcr_wells", "Indexed PCR products from the other wells", MaterialKind.LIBRARY)
    aliquot = graph.product("pcr_pool_contribution", "5 µL of the selected PCR well",
                           MaterialKind.LIBRARY,state=library.state)
    balance = graph.product("pcr_well_remainder", "Untransferred PCR well material",
                           MaterialKind.MOLECULAR,state=library.state)
    graph.react("allocate_pcr_pool", "Transfer the source-specified volume into the pool",
                StepKind.SPLIT,((library,InputRole.TEMPLATE),),(aliquot,balance),
                changes_molecule=False,source=finishing_source)
    graph.mark_terminal(Terminal(balance.id,Disposition.UNRESOLVED,"Its later fate is unassigned."))
    pooled = graph.product("pooled_pcr_library", "Pool of indexed PCR aliquots",
                           MaterialKind.LIBRARY, state=FINAL_LIBRARY)
    graph.react("pool_pcr_library", "Pool 5 µL from each PCR well", StepKind.POOL,
                ((aliquot, InputRole.TEMPLATE), (other_wells, InputRole.TEMPLATE)),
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
        (other_wells.id, "allocate_pcr_pool", "pool_pcr_library", column.id, "purify_pcr_pool", eluate.id),
        finishing_source)
    qc_source = SOURCE + " Online Methods and Supplementary Protocol §4, Library Clean Up and Quantification."
    sample = graph.product("bioanalyzer_sample", "Analytical material reserved for fragment quantification",
                           MaterialKind.QC)
    qubit_sample = graph.product("qubit_sample", "2 µL of the cleaned pool for dsDNA HS Qubit",
                                 MaterialKind.QC)
    retained = graph.product("retained_library", "Library stock retained for sequencing",
                             MaterialKind.LIBRARY,state=eluate.state)
    graph.react("allocate_final_qc", "Withdraw separate aliquots for final library measurements",
                StepKind.SPLIT,((eluate,InputRole.TEMPLATE),),(qubit_sample,sample,retained),
                changes_molecule=False,source=qc_source)
    qubit = graph.input("qubit_assay", "Qubit dsDNA HS assay", MaterialKind.CONDITION)
    qubit_result = graph.product("qubit_result", "Measured Qubit aliquot", MaterialKind.QC)
    qubit_concentration = graph.product("qubit_concentration", "Measured DNA concentration for assay dilution",
                                        MaterialKind.CONDITION)
    graph.react("measure_qubit", "Measure the cleaned pool with Qubit",
                StepKind.GENERIC,((qubit_sample,InputRole.TEMPLATE),(qubit,InputRole.CONDITION)),
                (qubit_result,qubit_concentration),changes_molecule=False,source=qc_source)
    graph.mark_terminal(Terminal(qubit_result.id,Disposition.QC,"Independent analytical sample."))
    diluted = graph.product("diluted_bioanalyzer_sample", "1 µL analytical input at about 4 ng/µL",
                            MaterialKind.QC)
    graph.react("prepare_bioanalyzer_sample", "Use the Qubit measurement to prepare the analytical dilution",
                StepKind.GENERIC,((sample,InputRole.TEMPLATE),(qubit_concentration,InputRole.CONDITION)),
                (diluted,),changes_molecule=False,source=qc_source)
    assay = graph.input("bioanalyzer_kit", "Agilent High Sensitivity Bioanalyzer kit 5067-4626",
                        MaterialKind.CONDITION)
    measured = graph.product("assayed_library_sample", "Assayed analytical library aliquot",
                             MaterialKind.QC)
    estimate = graph.product("library_concentration", "Measured concentration for the 200 bp–1 kb interval",
                             MaterialKind.CONDITION)
    graph.react("quantify_library", "Measure concentration in the reported fragment interval",
                StepKind.GENERIC,((diluted,InputRole.TEMPLATE),(assay,InputRole.CONDITION)),
                (measured,estimate),changes_molecule=False,source=qc_source)
    graph.mark_terminal(Terminal(measured.id,Disposition.QC,"Independent analytical sample."))
    normalized = graph.product("normalized_library", "Library pool diluted to 1 nM",
                               MaterialKind.LIBRARY,state=eluate.state)
    graph.react("normalize_library", "Use the Bioanalyzer result to prepare the 1 nM pool",
                StepKind.GENERIC,((retained,InputRole.TEMPLATE),(estimate,InputRole.CONDITION)),
                (normalized,),changes_molecule=False,source=qc_source)
    loaded = graph.product("loaded_library", "Library loaded at 0.8 pM on NextSeq 500",
                           MaterialKind.LIBRARY,state=eluate.state)
    graph.react("prepare_loading", "Prepare the pool for the reported run concentration",
                StepKind.GENERIC,((normalized,InputRole.TEMPLATE),),
                (loaded,),changes_molecule=False,source=qc_source)
    graph.declare_reviewed_scope(("allocate_final_qc",qubit.id,"measure_qubit","prepare_bioanalyzer_sample",
                                  assay.id,"quantify_library","normalize_library","prepare_loading",loaded.id),
                                 qc_source)
    graph.sequence(loaded, SequencingPlan(
        library=loaded.state, primers=tuple(SEQ_PRIMERS),
        acquired_roles=("Read 1", "Index 1 (i7)", "Index 2 (i5)", "Read 2"),
        read_lengths={"Read 1": 50, "Read 2": 50},
        read_uses={"Read 1": "include", "Read 2": "include",
                   "Index 1 (i7)": "demultiplex", "Index 2 (i5)": "demultiplex"},
        limitation="Index reads each acquire 18 imaged bases. Index 1 advances 27 dark cycles between codes, "
                   "and Index 2 advances 21. The dark cycles are omitted from the deposited index strings."))
    graph.declare_reviewed_scope((
        "nuclei","depletion_condition","deplete_nucleosomes","indexed_transposome",
        "tn5","tagment","sorting_rule","resort",
        "pcr_i5","pcr_i7","library_pcr","library"),SOURCE)
    return graph.require_publishable()
