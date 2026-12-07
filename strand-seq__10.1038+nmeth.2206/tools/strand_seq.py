"""Falconer et al. Strand-seq parental-template and historical PE library model."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import illumina as il
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, feature, panel, revcomp
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene
from chromatin_epigenetics import strand_selection_rows
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind)


def seg(name, top, tag=None, **kw):
    return Segment(name, top, tag, **kw)


TITLE = "Strand-seq — parental template-strand sequencing"
NOTES = "01_strand-seq.html"
SOURCE = 'Defining source: <a href="https://doi.org/10.1038/nmeth.2206">Falconer et al., <i>Nature Methods</i> (2012)</a>.'
SUMMARY = ("The walkthrough begins with replicated DNA carrying BrdU in nascent strands. "
           "Hoechst/UV nicks those strands after adapter ligation, leaving intact parental "
           "templates for amplification. The run reports paired 76-base reads and a seven-cycle "
           "barcode read. The model assigns six cycles to the physical barcode and the seventh "
           "to an adjacent fixed base, as explained under the source discrepancy.")
CAVEAT = ("Falconer et al. Online Methods, ‘DNA template strand library construction,’ prints seven N positions in the custom PCR primer but calls the assigned index a fault-tolerant hexamer; ‘Illumina sequencing’ specifies a seven-base index read. The model uses six variable bases and one adjacent fixed base, but the printed N run does not itself resolve that assignment. The paper names Illumina PE adapters and PE&nbsp;1.0; the adapter and standard read-primer bases below come from Illumina’s obsolete paired-end oligo table.")

# Falconer Online Methods. The apparent seven-N run is explicitly described as a
# fault-tolerant hexamer. The seven-cycle index read therefore continues into P7'.
INDEX_NT = 6
PE_ADAPTER_BOTTOM = il.TRUSEQ_READ1
INDEX_READ = "GATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCG"
# The printed index-read primer spans the adapter oligo and four adjacent bases.
# The old Read 2 primer is its reverse complement with the dA-junction base included.
PE_ADAPTER_TOP = INDEX_READ[:-4]
PE_READ2 = revcomp("A" + INDEX_READ)


def adapter_scene() -> Scene:
    sc = Scene()
    sc.strand("bottom", [
        seg("Read 1 fork arm", PE_ADAPTER_BOTTOM[:-13], "r1"),
        seg("PE stem complement", PE_ADAPTER_BOTTOM[-13:-1], "r1"),
        seg("3′ T", PE_ADAPTER_BOTTOM[-1], "r1"),
    ], label="PE adapter oligo")
    sc.anneal("top", [
        seg("PE stem", PE_ADAPTER_TOP[:12], "r2"),
        seg("PE fork arm", PE_ADAPTER_TOP[12:], "r2"),
    ], to="bottom", pair=("PE stem", "PE stem complement"),
              label="PE adapter oligo", mod5="p", unpaired=("PE fork arm",))
    sc.mark("bottom", "3′ T", "ligation overhang")
    return sc


def prepared_fragment():
    return Construct([Segment("Unassigned BrdU-labelled duplex interval", "X" * 18, placeholder=True)])


def tailed_fragment():
    return dA_tailed_scene(EndPreparedDuplex(prepared_fragment(), five_prime_phosphate=None),
                           label="Selected A-tailed fragment")


def adapter_geometry(substrate=None) -> AdapterLigationGeometry:
    adapter = adapter_scene()
    adapter.ligation_end("bottom", "3′ T", kind="cohesive", polarity="3-prime",
                         owner="adapter", text="adapter 3′ dT")
    if substrate is None:
        substrate = tailed_fragment()
    return AdapterLigationGeometry.known(
        "cohesive", adapter, substrate,
        statement="Falconer Online Methods specify fragment end repair and A tailing before Illumina PE adapter ligation; the obsolete Illumina paired-end oligo table prints the adapter 3′ dT.")


def pe1_segments():
    return [seg("P5", il.P5, "p5"),
            seg("Read 1 remainder", il.TRUSEQ_READ1[4:], "r1")]


def indexed_primer_segments():
    return [seg("P7", il.P7, "p7"),
            seg("hexamer index", "N" * INDEX_NT, "cbc", placeholder=True),
            seg("PE Read 2 arm", PE_READ2, "r2")]


PARENTAL_STRAND = Construct([
    seg("PE adapter at 5′ end", PE_ADAPTER_BOTTOM),
    seg("Unknown parental DNA", "X" * 36, placeholder=True),
    seg("3′ dA ligation junction", "A"),
    seg("PE adapter at 3′ end", PE_ADAPTER_TOP),
], name="Representative ligated parental strand")
_INDEXED_COPY = PrimerExtension(
    PARENTAL_STRAND,
    Construct(indexed_primer_segments(), name="Custom indexed PCR primer"),
    1 + len(PE_ADAPTER_TOP),
    "The indexed primer pairs to the historical PE arm and adjacent dA.",
)
_PE1_COPY = PrimerExtension(
    _INDEXED_COPY.product("Indexed extension product"),
    Construct(pe1_segments(), name="PE PCR Primer 1.0"),
    len(PE_ADAPTER_BOTTOM),
    "PE PCR Primer 1.0 pairs to the copied PE adapter arm.",
)
TOPOLOGY_PANELS = (
    ("Initial indexed PCR extension",
     panel(_INDEXED_COPY.rows(), caption="The custom primer pairs on intact parental DNA.")),
    ("PE PCR Primer 1.0 extension",
     panel(_PE1_COPY.rows(), caption="The historical PE PCR Primer 1.0 pairs to the copied adapter.")),
)


SEQ_PRIMERS = (
    sp.custom("Read 1", "obsolete PE Read 1", il.TRUSEQ_READ1,
              'Illumina "Oligonucleotide Sequences for Paired End DNA" (obsolete)'),
    sp.custom("Index 1 (i7)", "Strand-seq custom index primer", INDEX_READ,
              "Falconer et al. 2012 Online Methods",
              "Seven cycles report the six-base index and the adjacent first base of P7'."),
    sp.custom("Read 2", "obsolete PE Read 2", PE_READ2,
              'Illumina "Oligonucleotide Sequences for Paired End DNA" (obsolete)'),
)


def final_library() -> Construct:
    lib = Construct([
        *pe1_segments(),
        seg("retained parental template fragment", "X" * 36, placeholder=True),
        seg("PE Read 2 site", revcomp(PE_READ2), "r2"),
        seg("i7 reverse complement", "N" * INDEX_NT, "cbc", placeholder=True,
            feature=feature("cell_i7", "cell_barcode", "whitelist", whitelist="published hexamer index set")),
        seg("P7 reverse complement", il.P7_RC, "p7"),
    ], name="Strand-seq library")
    problems = sp.verify(lib, SEQ_PRIMERS,
                         required_roles=("Read 1", "Index 1 (i7)", "Read 2"))
    if problems:
        raise ValueError("invalid Strand-seq library: " + "; ".join(problems))
    return lib


FINAL_LIBRARY = final_library()
FINAL_CAPTION = "PCR-completed, single-index historical paired-end library. The six-base i7 identifies the cell; there is no i5 index."
SEQUENCING_INTRO = "Paired 76-nt reads used the obsolete Illumina PE primers. A third seven-cycle read is reported. The model assigns six cycles to the barcode and one to an adjacent fixed base; see the source discrepancy above."


def sections():
    return [
        ("Label nascent DNA during one S phase", strand_selection_rows()[:2],
         "Semiconservative replication leaves each chromatid with one parental template and one BrdU-containing newly synthesized strand."),
        ("Repair, A-tail and ligate the historical Illumina PE adapter", adapter_geometry().rows(),
         "The paper repairs and A-tails fragmented DNA before ligating PE adapters. The adapter's 3′ dT joins the fragment's 3′ dA overhang; ligation precedes strand destruction."),
        ("Destroy the nascent strand before PCR", strand_selection_rows()[2:],
         "Hoechst sensitization and UV nick BrdU DNA. PE 1.0 and the custom indexed primer then amplify only intact parental templates."),
    ]


def protocol_graph():
    graph=ProtocolGraph(TITLE,authority=SOURCE)
    cells=graph.input("cells","cells entering one S phase",MaterialKind.BIOLOGICAL,
                      primary=True)
    brdu=graph.input("brdu","BrdU nucleotide label",MaterialKind.MOLECULAR)
    replication=graph.input("replication_polymerase","cellular DNA replication machinery",
                            MaterialKind.CATALYST)
    replicated=graph.product("replicated","chromatids with BrdU-labelled nascent strands",
                             MaterialKind.MOLECULAR,
                             state=tuple(strand_selection_rows()[:2]))
    graph.react("label_nascent","Replicate once in BrdU",StepKind.EXTENSION,
                ((cells,InputRole.TEMPLATE),(brdu,InputRole.STRUCTURAL),
                 (replication,InputRole.CATALYST)),(replicated,))
    fragmented=graph.product("fragmented","fragmented BrdU-labelled DNA",
                             MaterialKind.MOLECULAR)
    mnase=graph.input("mnase","micrococcal nuclease",MaterialKind.CATALYST)
    graph.react("fragment_dna","Fragment genomic DNA",StepKind.FRAGMENTATION,
                ((replicated,InputRole.TEMPLATE),(mnase,InputRole.CATALYST)),
                (fragmented,))
    repair_enzymes=graph.input("repair_enzymes","DNA end-repair enzymes",
                               MaterialKind.CATALYST)
    repaired=graph.product("repaired","end-repaired BrdU-labelled fragments",
                           MaterialKind.MOLECULAR,
                           state=blunt_duplex_scene(prepared_fragment(), label="Selected blunt repaired duplex"),
                           inferred=True)
    graph.react("end_repair","INFERRED — blunt ends after fragment repair",StepKind.END_REPAIR,
                ((fragmented,InputRole.TEMPLATE),(repair_enzymes,InputRole.CATALYST)),
                (repaired,))
    prep_source = "Falconer et al., published Online Methods, Library construction (PMC3580294 line 122)"
    def recover_library_dna(key, starting, label, *, known_method=None):
        selection = graph.input(key + "_selection",
                                known_method or "Reported purification alternatives: PCI/ethanol or SPRI beads",
                                MaterialKind.SELECTION, source=prep_source)
        retained = graph.product(key + "_retained", label, MaterialKind.MOLECULAR, state=starting.state)
        excluded = graph.product(key + "_excluded", "Separated purification fractions", MaterialKind.WASTE)
        graph.react(key, label, StepKind.CLEANUP,
                    ((starting,InputRole.TEMPLATE),(selection,InputRole.SELECTION)),
                    (retained,excluded), changes_molecule=False, source=prep_source)
        graph.discard(excluded, "Outside the recovered DNA preparation.")
        graph.declare_reviewed_scope((selection.id,key),prep_source)
        return retained

    repaired = recover_library_dna("recover_end_repair", repaired, "Recover end-repaired BrdU-labelled DNA")
    tailing_enzymes=graph.input("tailing_enzymes","DNA dA-tailing enzymes",
                                MaterialKind.CATALYST)
    tailed=graph.product("tailed","3′-dA-tailed BrdU-labelled fragments",
                         MaterialKind.MOLECULAR, state=tailed_fragment())
    graph.react("a_tail","A-tail fragment ends",StepKind.TAILING,
                ((repaired,InputRole.TEMPLATE),(tailing_enzymes,InputRole.CATALYST)),
                (tailed,))
    tailed = recover_library_dna("recover_atailed", tailed, "Recover A-tailed DNA for adapter ligation")
    adapter=graph.input("pe_adapter","historical Illumina PE adapter",
                        MaterialKind.ADAPTER,state=tuple(adapter_scene().rows()))
    ligase=graph.input("adapter_ligase","PE adapter ligase",MaterialKind.CATALYST)
    ligated_state = Scene()
    ligated_state.strand("parental", list(PARENTAL_STRAND), label="Representative intact parental orientation")
    ligated_state.strand("nascent", [Segment("Adapter-bearing nascent strand with BrdU",
        "[nascent strand; BrdU positions unassigned]", placeholder=True)],
        label="Companion nascent strand. Full pairing and nick geometry are unassigned.")
    adapted=graph.product("adapted","PE-adapter-ligated BrdU-labelled DNA",
                          MaterialKind.MOLECULAR, state=ligated_state)
    graph.react("ligate_adapter","Ligate the historical Illumina PE adapter",
                StepKind.LIGATION,
                ((tailed,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),
                 (ligase,InputRole.CATALYST)),(adapted,),
                geometry=adapter_geometry(tailed.state))
    adapted = recover_library_dna("recover_ligation", adapted, "Recover adapter-ligated DNA before strand nicking",
                                 known_method="AMPure XP after ligation, followed by recovery in EB")
    damage=graph.input("hoechst_uv","Hoechst and UV strand-destruction condition",
                       MaterialKind.CONDITION)
    parental_state = Scene()
    parental_state.strand("parental", list(PARENTAL_STRAND), label=PARENTAL_STRAND.name)
    parental=graph.product("parental_templates","intact parental template strands",
                           MaterialKind.MOLECULAR, state=parental_state)
    nicked = Scene()
    for side in ("left", "right"):
        part = Segment(side + " BrdU-containing region", "N" * 10, placeholder=True)
        nicked.strand(side, (part,), label="Representative daughter-strand interval beside a nick")
    nicked.note("left", "Fragments represent an interrupted nascent backbone. "
                        "Nick position, end chemistry and physical association remain unassigned.")
    nascent=graph.product("damaged_nascent","nicked BrdU-containing nascent strands",
                          MaterialKind.MOLECULAR, state=nicked)
    graph.react("destroy_nascent","Nick BrdU-containing nascent strands selectively",
                StepKind.CHEMICAL_CONVERSION,
                ((adapted,InputRole.TEMPLATE),(damage,InputRole.CONDITION)),
                (parental,nascent))
    pe1=graph.input("pe1_primer","Illumina PE 1.0 PCR primer",MaterialKind.OLIGO,
                    state=_PE1_COPY.primer)
    indexed=graph.input("indexed_primer","custom P7/index/PE2 PCR primer",
                        MaterialKind.OLIGO, state=_INDEXED_COPY.primer)
    polymerase=graph.input("pcr_polymerase","Phusion HF master mix",MaterialKind.CATALYST)
    amplified=graph.product("amplified_library", "PCR library with possible original DNA carryover",
                            MaterialKind.LIBRARY, state=FINAL_LIBRARY)
    graph.react("library_pcr","Amplify intact parental-template molecules: 15 Phusion HF PCR cycles",
                StepKind.PCR,
                ((parental,InputRole.TEMPLATE),(nascent,InputRole.TEMPLATE),(pe1,InputRole.STRUCTURAL),
                 (indexed,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST)),
                (amplified,),geometry=StrandPCRGeometry(
                    parental.state,
                    (PCRStrandContact("parental", indexed.id, _INDEXED_COPY.primer,
                                      _INDEXED_COPY.anneal_nt),),
                    "The indexed primer can contact the displayed intact parental strand. "
                    "PE1.0 uses the subsequent copied strand. Exact index identity and "
                    "amplification across the mixture remain unresolved.", template_id=parental.id))
    cleaned = recover_library_dna(
        "recover_amplified", amplified, "Recover amplified Strand-seq library",
        known_method="AMPure XP cleanup and EB elution after PCR",
    )
    qc_source = "Falconer et al., published Library construction and Illumina sequencing, lines 122–126"
    size_sample = graph.product("individual_size_sample", "Individual library sizing aliquot",
                                MaterialKind.MOLECULAR, state=cleaned.state)
    indexed_stock = graph.product("individual_indexed_stock", "Indexed library retained for pooling",
                                  MaterialKind.LIBRARY, state=cleaned.state)
    graph.react("allocate_individual_sizing", "Separate an aliquot for sizing before pooling",
                StepKind.SPLIT, ((cleaned, InputRole.TEMPLATE),), (size_sample, indexed_stock),
                changes_molecule=False, source=qc_source)
    chip = graph.input("individual_sizing_chip", "Agilent High Sensitivity chip", MaterialKind.CONDITION,
                       source=qc_source)
    size_trace = graph.product("individual_size_trace", "Individual Strand-seq library size trace",
                               MaterialKind.QC)
    graph.react("size_individual_library", "Check the individual indexed library size distribution",
                StepKind.GENERIC, ((size_sample, InputRole.TEMPLATE), (chip, InputRole.CONDITION)),
                (size_trace,), changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(size_trace.id, Disposition.QC, "Separate analytical sample."))
    other_libraries = graph.input("other_indexed_libraries", "Other indexed Strand-seq libraries",
                                  MaterialKind.LIBRARY, source=qc_source)
    pooled = graph.product("pooled_libraries", "Pooled indexed Strand-seq libraries",
                           MaterialKind.LIBRARY, state=indexed_stock.state)
    graph.react("pool_libraries", "Pool the indexed libraries for sequencing",
                StepKind.POOL, ((indexed_stock, InputRole.TEMPLATE), (other_libraries, InputRole.TEMPLATE)),
                (pooled,), changes_molecule=False, source=qc_source)
    gel = graph.input("library_size_gel", "Novex TBE PAGE gel", MaterialKind.SELECTION, source=qc_source)
    selected_pool = graph.product("size_selected_pool", "Recovered 200–400 bp pooled Strand-seq library",
                            MaterialKind.LIBRARY, state=pooled.state)
    excluded = graph.product("outside_selected_size", "Material outside the recovered gel region",
                             MaterialKind.WASTE)
    graph.react("select_pooled_library", "Recover the 200–400 bp region of the pooled library",
                StepKind.SELECTION, ((pooled, InputRole.TEMPLATE), (gel, InputRole.SELECTION)),
                (selected_pool, excluded), changes_molecule=False, source=qc_source)
    graph.discard(excluded, "Excluded by the gel workup. Recovery of individual species is unassigned.")
    graph.declare_reviewed_scope(("allocate_individual_sizing", chip.id, "size_individual_library",
                                  other_libraries.id, "pool_libraries", gel.id, "select_pooled_library"), qc_source)
    quantification = graph.input("pooled_library_qc",
                                  "Agilent DNA 1000, Nanodrop quantification and Qubit concentration confirmation",
                                  MaterialKind.CONDITION, source=qc_source)
    library = graph.product("library", "Size-selected pool diluted for sequencing",
                            MaterialKind.LIBRARY, state=selected_pool.state)
    graph.react("prepare_pool_for_sequencing", "Quantify and dilute the selected pool for sequencing",
                StepKind.GENERIC, ((selected_pool, InputRole.TEMPLATE),
                                   (quantification, InputRole.CONDITION)), (library,),
                changes_molecule=False, source=qc_source,
                reason="The original specifies dilution to 10 nM. Measurement allocations are unassigned.")
    graph.declare_reviewed_scope((quantification.id, "prepare_pool_for_sequencing"), qc_source)
    graph.sequence(library, SequencingPlan(
        library=library.state, primers=tuple(SEQ_PRIMERS),
        acquired_roles=("Read 1", "Index 1 (i7)", "Read 2"),
        read_lengths={"Read 1": 76, "Index 1 (i7)": 7, "Read 2": 76},
        limitation="The original Illumina sequencing Methods report paired 76-base reads "
                   "with an intervening seven-base custom read for the six-base barcode.",
    ))
    graph.declare_reviewed_scope((
        "cells","brdu","replication_polymerase","label_nascent","mnase","fragment_dna",
        "repair_enzymes","end_repair","tailing_enzymes","a_tail","pe_adapter",
        "adapter_ligase","ligate_adapter","hoechst_uv","destroy_nascent",
        "pe1_primer","indexed_primer","pcr_polymerase","library_pcr","library"),SOURCE)
    return graph.require_publishable()
