"""Sequence model for Smallwood et al. scBS-seq (Nature Methods, 2014).

The defining paper prints oligo1, oligo2 and PE1.0 and cites Quail et al. for the
indexed iPCRTag primer.  Quail's Supplementary Table 1 prints that primer family,
the PE adapter and the dedicated index-read primer.
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import illumina as il
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, feature, revcomp
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind)
from protocol_model import role


def _seg(name, top, tag=None, **kw):
    return Segment(name=name, top=top, tag=tag, **kw)


# Printed verbatim in the scBS-seq Online Methods.
OLIGO1_HANDLE = "CTACACGACGCTCTTCCGATCT"
OLIGO2_HANDLE = "TGCTGAACCGCTCTTCCGATCT"
RANDOM_NT = 9
PE1 = il.P5 + il.TRUSEQ_READ1[4:]  # the shared ACAC is present only once

# Quail et al. 2012, doi:10.1038/nmeth.1814, Supplementary Table 1.
IPCRTAG_INDEX_NT = 8
READ2_PRIMER = il.PE_READ2_PRIMER
IPCRTAG_3_ARM = "GAGAT" + READ2_PRIMER
IPCRTAG_T1 = il.P7 + "AACGTGAT" + IPCRTAG_3_ARM
INDEX_PRIMER = "AAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTC"


def oligo1_segments() -> list[Segment]:
    return [_seg("oligo1 handle", OLIGO1_HANDLE, "r1"),
            _seg("N9", "N" * RANDOM_NT, placeholder=True)]


def oligo1_product_segments() -> list[Segment]:
    return [*oligo1_segments(), _seg("Copy of converted genomic DNA", "XXX", placeholder=True)]


def oligo2_segments() -> list[Segment]:
    return [_seg("oligo2 handle", OLIGO2_HANDLE, "r2"),
            _seg("N9", "N" * RANDOM_NT, placeholder=True)]


def ipcrtag_primer_segments() -> list[Segment]:
    """Quail iPCRTag primer family; the eight-base member index is variable."""
    return [
        _seg("P7", il.P7, "p7"),
        _seg("i7", "I" * IPCRTAG_INDEX_NT, "cbc", placeholder=True,
             feature=feature("cell_i7", "cell_barcode", "whitelist", whitelist="published iPCRTag primer set")),
        _seg("3' arm", IPCRTAG_3_ARM, "r2"),
    ]


def initial_pcr_copies():
    native = Construct([
        _seg("oligo2 handle", OLIGO2_HANDLE),
        _seg("oligo2 N9", "N" * RANDOM_NT, placeholder=True),
        _seg("Unknown converted insert", "X" * 28, placeholder=True),
        _seg("Copied oligo1 N9", "N" * RANDOM_NT, placeholder=True),
        _seg("Copied oligo1 handle", revcomp(OLIGO1_HANDLE)),
    ], name="Representative oligo2 extension reaching the oligo1 handle")
    first = PrimerExtension(
        native, Construct([_seg("PE1.0", PE1)], name="PE1.0"),
        len(OLIGO1_HANDLE), "PE1.0 pairs to the copied oligo1 handle.",
    )
    second = PrimerExtension(
        first.product("PE1.0 extension"),
        Construct([_seg("iPCRTag T1", IPCRTAG_T1)], name="iPCRTag T1 example"),
        len(OLIGO2_HANDLE), "iPCRTag T1 pairs to the copied oligo2 handle.",
    )
    return first, second


def final_library(insert_nt: int = 28) -> Construct:
    """Indexed library, top strand 5'->3' from P5 to P7'.

    A short placeholder insert keeps the page readable.  The two N9s are random
    priming sequence, not UMIs, despite sharing the UMI colour token.
    """
    insert = "X" * insert_nt if insert_nt <= 20 else "XXXXXXXXXX...XXXXXXXXXX"
    lib = Construct([
        # P5 and Read 1 overlap by ACAC in PE1, so segment the 58-nt primer this way.
        _seg("P5", il.P5, "p5"),
        _seg("Read 1 remainder", il.TRUSEQ_READ1[4:], "r1"),
        _seg("oligo1 N9", "N" * RANDOM_NT, placeholder=True),
        _seg("bisulfite insert", insert, placeholder=True),
        _seg("oligo2 N9", "N" * RANDOM_NT, placeholder=True),
        _seg("index-read site", revcomp(IPCRTAG_3_ARM), "r2"),
        _seg("i7", "I" * IPCRTAG_INDEX_NT, "cbc", placeholder=True,
             feature=feature("cell_i7", "cell_barcode", "whitelist", whitelist="published iPCRTag primer set")),
        _seg("P7'", il.P7_RC, "p7"),
    ], name="scBS-seq indexed library")
    problems = sp.verify(lib, SEQ_PRIMERS,
                         required_roles=("Read 1", "Index 1 (i7)", "Read 2"))
    if problems:
        raise ValueError("invalid scBS-seq final library: " + "; ".join(problems))
    return lib


SEQ_PRIMERS = [
    sp.custom("Read 1", "TruSeq Read 1", il.TRUSEQ_READ1,
              'Illumina "Illumina Adapter Sequences" #1000000002694'),
    sp.custom("Index 1 (i7)", "historical iPCRTag index primer", INDEX_PRIMER,
              "Quail et al. 2012 Supplementary Table 1"),
    sp.custom("Read 2", "historical paired-end Read 2", READ2_PRIMER,
              'Illumina "Oligonucleotide Sequences for Paired End DNA" (obsolete)'),
]


def protocol_graph() -> ProtocolGraph:
    source = "Defining source: https://doi.org/10.1038/nmeth.3035"
    graph = ProtocolGraph("scBS-seq", authority=source)
    genome = graph.input("genome", "single-cell genomic DNA",
                         MaterialKind.BIOLOGICAL, primary=True)
    bisulfite = graph.input("bisulfite", "bisulfite-conversion conditions",
                            MaterialKind.CONDITION)
    converted_strand = Scene()
    converted_strand.strand("converted DNA", [role("variable bisulfite-converted genomic fragment")],
                            label="Selected single-stranded conversion product")
    converted = graph.product("converted_dna", "fragmented bisulfite-converted DNA",
                              MaterialKind.MOLECULAR, state=converted_strand)
    graph.react("bisulfite_conversion", "Bisulfite-convert and fragment genomic DNA",
                StepKind.CHEMICAL_CONVERSION,
                ((genome, InputRole.TEMPLATE), (bisulfite, InputRole.CONDITION)),
                (converted,))
    oligo1 = graph.input("oligo1", "biotinylated oligo1 random primer",
                         MaterialKind.OLIGO,
                         state=OLIGO1_HANDLE + "N" * RANDOM_NT,
                         source=source + "; Online Methods, [Btn]oligo1")
    klenow = graph.input("klenow", "Klenow exo- polymerase",
                         MaterialKind.CATALYST)
    soluble_oligo1 = Scene()
    soluble_oligo1.strand("oligo1_copy", oligo1_product_segments(), mod5="biotin",
                          label="Selected first-extension product")
    first = graph.product("oligo1_products", "displaced oligo1 extension products",
                          MaterialKind.MOLECULAR, state=soluble_oligo1)
    graph.react("oligo1_extension", "Random-prime for five extension cycles",
                StepKind.EXTENSION,
                ((converted, InputRole.TEMPLATE), (oligo1, InputRole.STRUCTURAL),
                 (klenow, InputRole.CATALYST)), (first,))
    exo = graph.input("exonuclease_i", "Exonuclease I for unused oligo1",
                      MaterialKind.CATALYST)
    cleaned = graph.product("primer_cleaned", "Oligo1 extension products with primer-digestion products",
                            MaterialKind.MOLECULAR, state=first.state)
    graph.react("remove_free_oligo1", "Digest unused oligo1 with Exonuclease I",
                StepKind.DIGESTION,
                ((first, InputRole.TEMPLATE), (exo, InputRole.CATALYST)),
                (cleaned,))
    ampure = graph.input("ampure", "AMPure XP cleanup beads", MaterialKind.SELECTION)
    purified = graph.product("purified_oligo1_products", "purified oligo1 extension products",
                             MaterialKind.MOLECULAR, state=cleaned.state)
    ampure_waste = graph.product("ampure_waste", "removed short fragments and buffer",
                                 MaterialKind.WASTE)
    graph.react("ampure_cleanup", "Purify oligo1 products with AMPure XP",
                StepKind.CLEANUP,
                ((cleaned, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)),
                (purified, ampure_waste))
    graph.discard(ampure_waste, "unretained material is removed during AMPure purification")
    beads = graph.input("streptavidin_beads", "streptavidin capture beads",
                        MaterialKind.SELECTION)
    bound_oligo1 = Scene()
    bound_oligo1.strand("oligo1_copy", oligo1_product_segments(), mod5="biotin",
                        label="First-extension product on streptavidin beads")
    captured = graph.product("captured_products", "bead-bound oligo1 products",
                             MaterialKind.MOLECULAR, state=bound_oligo1)
    rejected = graph.product("uncaptured_material", "uncaptured conversion products",
                             MaterialKind.WASTE)
    graph.react("capture", "Capture biotinylated products on streptavidin beads",
                StepKind.AFFINITY_CAPTURE,
                ((purified, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (captured, rejected))
    graph.discard(rejected, "Unbound material is removed after magnetic capture")

    def wash(key, template, label):
        buffer = graph.input(key + "_buffer", label, MaterialKind.CONDITION)
        retained = graph.product(key + "_retained", "Washed bead-associated DNA",
                                 MaterialKind.MOLECULAR, state=template.state)
        liquid = graph.product(key + "_liquid", "Separated wash liquid", MaterialKind.WASTE)
        graph.react(key, label, StepKind.CLEANUP,
                    ((template, InputRole.TEMPLATE), (buffer, InputRole.CONDITION)),
                    (retained, liquid))
        graph.discard(liquid, "Removed at this wash stage")
        return retained

    alkali_washed = wash("alkali_wash", captured, "Wash captured DNA twice with 0.1 N NaOH")
    ready = wash("tris_wash", alkali_washed, "Wash the beads twice with 10 mM Tris-Cl")
    oligo2 = graph.input("oligo2", "oligo2 random primer", MaterialKind.OLIGO,
                         state=OLIGO2_HANDLE + "N" * RANDOM_NT,
                         source=source + "; Online Methods, oligo2")
    first_copy, _ = initial_pcr_copies()
    dual_handle_state = Scene()
    dual_handle_state.strand("bead_bound_oligo1", oligo1_product_segments(), mod5="biotin",
                             label="Retained bead-bound first-extension template")
    dual_handle_state.strand("oligo2_copy", list(first_copy.template),
                             label=first_copy.template.name)
    second = graph.product("dual_handle_products", "dual-handle extension products",
                           MaterialKind.MOLECULAR, state=dual_handle_state)
    oligo2_klenow = graph.input("oligo2_klenow", "Klenow exo− added after heating and cooling",
                                MaterialKind.CATALYST)
    graph.react("oligo2_extension", "Random-prime the captured strand with oligo2",
                StepKind.EXTENSION,
                ((ready, InputRole.TEMPLATE), (oligo2, InputRole.STRUCTURAL),
                 (oligo2_klenow, InputRole.CATALYST)), (second,))
    pcr_template = wash("pre_pcr_wash", second, "Wash the beads with Tris-Cl before PCR")
    forward = graph.input("pe1_primer", "PE1.0 forward PCR primer", MaterialKind.OLIGO,
                          state=first_copy.primer, source=source + "; Online Methods, PE1.0")
    reverse = graph.input("ipcrtag_primer", "indexed iPCRTag reverse primer",
                          MaterialKind.OLIGO, state=IPCRTAG_T1,
                          source="Quail et al. 2012, doi:10.1038/nmeth.1814, Supplementary Table 1 iPCRtagT1")
    polymerase = graph.input(
        "pcr_polymerase", "KAPA HiFi HotStart DNA Polymerase in HiFi Fidelity Buffer",
        MaterialKind.CATALYST, source=source + "; Online Methods, Single-cell Library Preparation")
    amplified = graph.product("amplified_library", final_library().name, MaterialKind.MOLECULAR,
                            state=final_library())
    graph.react("indexed_pcr", "Add flow-cell arms and the cell index: 12–13 PCR cycles",
                StepKind.PCR,
                ((pcr_template, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (amplified,), geometry=StrandPCRGeometry(
                    pcr_template.state,
                    (PCRStrandContact("oligo2_copy", forward.id, first_copy.primer,
                                      first_copy.anneal_nt),),
                    "PE1.0 contacts the selected oligo2 extension that reaches the oligo1 handle. "
                    "The indexed primer uses the subsequent copy. Other precursor classes "
                    "and the study-specific index remain unresolved."))
    final_beads = graph.input("final_ampure", "Fresh 0.8× AMPure XP cleanup", MaterialKind.SELECTION)
    library = graph.product("library", "Purified indexed scBS-seq library", MaterialKind.LIBRARY,
                            state=amplified.state)
    final_waste = graph.product("final_ampure_waste", "Excluded PCR cleanup fractions", MaterialKind.WASTE)
    graph.react("final_cleanup", "Purify amplified library with 0.8× AMPure XP",
                StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (final_beads, InputRole.SELECTION)),
                (library, final_waste))
    graph.discard(final_waste, "Removed in the final magnetic cleanup")
    finishing_source = source + "; Online Methods, Single-cell Library Preparation"
    size_sample = graph.product("library_size_sample", "Analytical library size sample",
                                MaterialKind.MOLECULAR,state=library.state)
    quant_sample = graph.product("library_quant_sample", "Analytical library concentration sample",
                                 MaterialKind.MOLECULAR,state=library.state)
    production = graph.product("library_production", "Retained indexed single-cell library",
                               MaterialKind.LIBRARY,state=library.state)
    graph.react("allocate_library_assays","Allocate analytical samples from the purified library",
                StepKind.SPLIT,((library,InputRole.TEMPLATE),),(size_sample,quant_sample,production),
                changes_molecule=False,source=finishing_source)
    for assay, sample, method in (
        ("size", size_sample, "Agilent Bioanalyzer High-Sensitivity DNA chip"),
        ("concentration", quant_sample, "KAPA Library Quantification Kit for Illumina"),
    ):
        supplies = graph.input(assay+"_assay", method, MaterialKind.CONDITION,source=finishing_source)
        result = graph.product(assay+"_measurement", "Assayed "+assay+" sample", MaterialKind.QC)
        graph.react("measure_"+assay,"Measure library "+assay,StepKind.GENERIC,
                    ((sample,InputRole.TEMPLATE),(supplies,InputRole.CONDITION)),(result,),
                    changes_molecule=False,source=finishing_source)
        graph.mark_terminal(Terminal(result.id,Disposition.QC,"Separate analytical material."))
        graph.declare_reviewed_scope((supplies.id,"measure_"+assay),finishing_source)
    peers = graph.input("peer_indexed_libraries","11–13 separately indexed single-cell libraries",
                        MaterialKind.LIBRARY,source=finishing_source)
    pool = graph.product("sequencing_pool","Pool of 12–14 single-cell libraries",MaterialKind.LIBRARY,
                         state=production.state)
    graph.react("pool_libraries","Pool indexed single-cell libraries before sequencing",StepKind.POOL,
                ((production,InputRole.TEMPLATE),(peers,InputRole.TEMPLATE)),(pool,),
                changes_molecule=False,source=finishing_source)
    graph.declare_reviewed_scope(("allocate_library_assays",peers.id,"pool_libraries",pool.id),finishing_source)
    graph.sequence(pool, SequencingPlan(
        library=final_library(), primers=tuple(SEQ_PRIMERS),
        acquired_roles=("Read 1", "Index 1 (i7)", "Read 2"),
        read_lengths={"Read 1": 100, "Read 2": 100},
        limitation="The iPCRTag index has eight bases. The exact index cycle count is unassigned. "
                   "GSE56879 single-oocyte sample GSM1370522 (SRX520354) documents downstream clipping of the first nine bases of both mates before single-end alignment. "
                   "The 100-base acquired read lengths describe the instrument reads.",
        read_uses={"Read 1": "include", "Index 1 (i7)": "demultiplex",
                   "Read 2": "include"}))
    graph.declare_reviewed_scope((
        "genome", "bisulfite", "bisulfite_conversion", "oligo1", "klenow",
        "oligo1_extension", "exonuclease_i", "remove_free_oligo1",
        "ampure", "ampure_cleanup", "streptavidin_beads", "capture", "oligo2",
        "alkali_wash_buffer", "alkali_wash", "tris_wash_buffer", "tris_wash",
        "oligo2_klenow", "pre_pcr_wash_buffer", "pre_pcr_wash",
        "oligo2_extension", "pe1_primer", "ipcrtag_primer", "pcr_polymerase",
        "indexed_pcr", "final_ampure", "final_cleanup", "library"), source)
    return graph.require_publishable()
