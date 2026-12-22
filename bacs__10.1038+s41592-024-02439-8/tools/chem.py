"""Private BACS preview of the human untreated-control cDNA library handoff."""
from copy import deepcopy
from dataclasses import replace
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from illumina import P5, P7, P7_RC, TRIM_SEEN_IN_READ1, TRIM_SEEN_IN_READ2, TRUSEQ_READ1, TRUSEQ_READ2
from page import head, info
from pcr import PCRStrandContact, StrandPCRGeometry
from protocol_graph import (AnnotationSlot, DepositedReadLayout, DetailView, Disposition, InputRole,
                            MaterialKind, ProtocolGraph, SequencingPlan, SourceCoverage, SourceItem, StepKind,
                            Terminal)
from seqprimers import TRUSEQ, feature_spans
from protocol_views import render_annotations

PAGE_FILE = "bacs.html"
SOURCE = "doi:10.1038/s41592-024-02439-8, Methods: BACS for Ψ detection and bioinformatic analysis"
RNA_ADAPTER = Segment("RNA-target adapter", TRIM_SEEN_IN_READ2[:19])
RT_TAIL = Segment("RT primer 5′ base", TRUSEQ_READ1[-20:-19])
RT_ARM = Segment("RT primer adapter contact", TRUSEQ_READ1[-19:])
UMI = Segment("6-base UMI", "NNNNNN", "umi", placeholder=True, length_bp=6,
              feature=feature("cdna_umi", "umi", "random"))
ADAPTER = Segment("cDNA adapter arm", TRIM_SEEN_IN_READ1[:22])
ARCHIVE = DepositedReadLayout("SRR27276083", (("Read 1", 60), ("Read 2", 60)),
                             "https://www.ncbi.nlm.nih.gov/sra/SRR27276083")


def strand(label, parts, *, mod5="", mod3=""):
    sc = Scene()
    sc.strand("strand", list(parts), label=label, mod5=mod5, mod3=mod3)
    return sc


def silane_cleanup(graph, ident, template, label, elution_volume):
    beads = graph.input(ident + "_beads", "Dynabeads MyOne Silane", MaterialKind.SELECTION)
    water = graph.input(ident + "_water", f"{elution_volume} µL nuclease-free water for elution",
                        MaterialKind.CONDITION, source=SOURCE)
    graph.declare_reviewed_scope((water.id,), "Published BACS Methods, PMC11541003 line 258")
    retained = graph.product(ident + "_eluate", label, MaterialKind.MOLECULAR, state=template.state)
    separated = graph.product(ident + "_remainder", "Physically separated cleanup fraction", MaterialKind.WASTE)
    graph.react(ident, label, StepKind.CLEANUP,
                ((template, InputRole.TEMPLATE), (beads, InputRole.SELECTION),
                 (water, InputRole.CONDITION)), (retained, separated))
    graph.discard(separated, "Outside the recovered eluate; partition is unquantified.")
    return retained


def protocol_graph():
    graph = ProtocolGraph("BACS human untreated-control library handoff",
                          authority=SOURCE, representation="published_instance")
    rna_region = Segment("HeLa transcript window", "N" * 12, placeholder=True)
    adapted_rna = graph.input(
        "adapted_control_rna", "Published untreated HeLa control aliquot after RNA adapter ligation",
        MaterialKind.MOLECULAR, state=strand("Adapter-ligated RNA", (rna_region, RNA_ADAPTER), mod3="SpC3"),
        primary=True,
    )
    rt_nucleotides = graph.input("rt_nucleotides", "Published dNTP mix added with the RT primer",
                                 MaterialKind.MOLECULAR, source=SOURCE)
    rt_oligo = graph.input("rt_primer", "Published 20-base BACS RT primer", MaterialKind.OLIGO,
                           state=strand("RT primer", (RT_TAIL, RT_ARM), mod3="OH"))
    paired = Scene()
    paired.strand("RNA template", (rna_region, RNA_ADAPTER), mod3="SpC3")
    paired.anneal("RT primer", (RT_TAIL, RT_ARM), to="RNA template",
                  pair=(RT_ARM.name, RNA_ADAPTER.name), mod3="OH")
    annealed = graph.product("annealed_rt", "Selected RT-primer contact on the control RNA adapter",
                             MaterialKind.MOLECULAR, state=paired)
    graph.react("anneal_rt", "Pair the source RT primer to the RNA adapter",
                StepKind.HYBRIDIZATION, ((adapted_rna, InputRole.TEMPLATE),
                                        (rt_oligo, InputRole.STRUCTURAL),
                                        (rt_nucleotides, InputRole.STRUCTURAL)), (annealed,))
    reverse_transcriptase = graph.input("rt_enzyme", "Maxima H− reverse transcriptase", MaterialKind.CATALYST)
    recovered_primer = graph.product("retained_rt_primer", "RT primer in the same annealed mixture",
                                     MaterialKind.OLIGO, state=rt_oligo.state)
    rt_template = graph.product("rt_template", "RNA template in the same annealed mixture",
                                MaterialKind.MOLECULAR, state=annealed.state)
    retained_nt = graph.product("retained_rt_nucleotides", "dNTPs in the same annealed mixture",
                                MaterialKind.MOLECULAR)
    rt_buffer = graph.input("rt_buffer", "Maxima H− RT buffer and RiboLock RNase Inhibitor",
                            MaterialKind.CONDITION, source=SOURCE)
    graph.react("rt_components", "Carry the co-present template, primer and dNTPs into reverse transcription",
                StepKind.GENERIC, ((annealed, InputRole.TEMPLATE),),
                (rt_template, recovered_primer, retained_nt), changes_molecule=False)
    hybrid = Scene()
    hybrid.strand("RNA template", (rna_region, RNA_ADAPTER), mod3="SpC3")
    copied = Segment("Copied HeLa cDNA interval", revcomp(rna_region.top), placeholder=True,
                     note="Displayed width is schematic. The native insert length is unassigned.")
    hybrid.anneal("cDNA", (RT_TAIL, RT_ARM, copied), to="RNA template",
                  pair=(RT_ARM.name, RNA_ADAPTER.name), mod3="OH")
    mixture = graph.product("rt_mixture", "Representative RNA/cDNA hybrid and RT reaction companions",
                             MaterialKind.MOLECULAR, state=hybrid)
    graph.react("copy_rna", "Extend the RT primer into the HeLa RNA template",
                StepKind.REVERSE_TRANSCRIPTION, ((rt_template, InputRole.TEMPLATE),
                                                 (recovered_primer, InputRole.STRUCTURAL),
                                                 (retained_nt, InputRole.STRUCTURAL),
                                                 (rt_buffer, InputRole.CONDITION),
                                                 (reverse_transcriptase, InputRole.CATALYST)), (mixture,))
    exoi = graph.input("exoi", "Exonuclease I for excess primer removal", MaterialKind.CATALYST)
    digested = graph.product("primer_digested", "RT mixture after excess primer digestion",
                             MaterialKind.MOLECULAR, state=mixture.state)
    graph.react("remove_excess_primer", "Digest excess RT primer with Exonuclease I",
                StepKind.DIGESTION, ((mixture, InputRole.TEMPLATE), (exoi, InputRole.CATALYST)),
                (digested,))
    edta = graph.input("exoi_edta", "EDTA to quench exonuclease treatment", MaterialKind.CONDITION)
    quenched = graph.product("exoi_quenched", "RNA/cDNA hybrid in the stopped exonuclease mixture",
                             MaterialKind.MOLECULAR, state=digested.state)
    graph.react("quench_exoi", "Stop excess-primer digestion with EDTA", StepKind.QUENCHING,
                ((digested, InputRole.TEMPLATE), (edta, InputRole.CONDITION)), (quenched,))
    hydrolysis = graph.input("rna_hydrolysis", "NaOH and heat for hydrolysis", MaterialKind.CONDITION)
    cdna_state = strand("Control first strand", hybrid.strands["cDNA"].segs, mod3="OH")
    hydrolyzed = graph.product("rna_hydrolyzed", "First-strand cDNA alongside RNA hydrolysis products",
                               MaterialKind.MOLECULAR, state=cdna_state)
    graph.react("remove_rna", "Hydrolyze the RNA template without a physical cleanup",
                StepKind.CHEMICAL_CONVERSION, ((quenched, InputRole.TEMPLATE),
                                                (hydrolysis, InputRole.CONDITION)), (hydrolyzed,))
    acid = graph.input("hydrolysis_neutralizer", "HCl for neutralization", MaterialKind.CONDITION)
    cdna = graph.product("cdna", "Neutralized cDNA preparation before Silane purification",
                         MaterialKind.MOLECULAR, state=cdna_state)
    graph.react("neutralize_hydrolysis", "Neutralize the hydrolysis mixture before cleanup",
                StepKind.QUENCHING, ((hydrolyzed, InputRole.TEMPLATE),
                                     (acid, InputRole.CONDITION)), (cdna,))
    purified = silane_cleanup(graph, "before_ligation", cdna, "Recover first-strand cDNA eluate", 13)
    adapter = graph.input("cdna_adapter", "5′-phosphorylated, 3′-blocked cDNA adapter", MaterialKind.ADAPTER,
                          state=strand("cDNA adapter", (UMI, ADAPTER), mod5="P", mod3="SpC3"), source=SOURCE)
    ligase = graph.input("ligase", "T4 RNA ligase 1", MaterialKind.CATALYST)
    atp = graph.input("adapter_ligation_atp", "ATP for adapter ligation", MaterialKind.MOLECULAR)
    ligation_conditions = graph.input("adapter_ligation_conditions",
                                      "T4 RNA ligase buffer, PEG 8000 and DMSO",
                                      MaterialKind.CONDITION)
    ready = Scene()
    accepted = purified.state.strands["strand"]
    donor = adapter.state.strands["strand"]
    ready.strand("cdna", accepted.segs, label="Control cDNA acceptor", mod3=accepted.mod3)
    ready.strand("adapter", donor.segs, label=adapter.label, mod5=donor.mod5, mod3=donor.mod3)
    ready.ligation_end("cdna", copied.name, kind="single-strand", polarity="3-prime", owner="substrate")
    ready.ligation_end("adapter", UMI.name, kind="single-strand", polarity="5-prime", owner="adapter")
    geometry = AdapterLigationGeometry.known(
        "single-strand", purified.state, ready, statement="Ligate the donor 5′ phosphate to the compatible cDNA 3′ hydroxyl.")
    product_state = strand("UMI adapter on the cDNA 3′ end", (*accepted.segs, *donor.segs), mod3=donor.mod3)
    product_state.junction("strand", copied.name, UMI.name, text="sealed cDNA–adapter junction")
    joined = graph.product("ligated_cdna", "cDNA with a covalently attached UMI adapter",
                           MaterialKind.MOLECULAR, state=product_state)
    anneal_heat = graph.input("cdna_adapter_heat", "70 °C for 2 min, then immediately on ice",
                              MaterialKind.CONDITION)
    prepared = graph.product("preheated_cdna", "Heat-treated cDNA in the adapter mixture",
                             MaterialKind.MOLECULAR, state=purified.state)
    prepared_adapter = graph.product("preheated_adapter", "Adapter in the same heat-treated mixture",
                                     MaterialKind.ADAPTER, state=adapter.state)
    graph.react("prepare_cdna_adapter", "Combine the cDNA with the UMI adapter",
                StepKind.THERMAL_TREATMENT,
                ((purified, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (anneal_heat, InputRole.CONDITION)),
                (prepared, prepared_adapter), changes_molecule=False, source=SOURCE)
    graph.react("attach_cdna_adapter", "Ligate the UMI adapter to the recovered cDNA 3′ end", StepKind.LIGATION,
                ((prepared, InputRole.TEMPLATE), (prepared_adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST), (atp, InputRole.STRUCTURAL),
                 (ligation_conditions, InputRole.CONDITION)),
                (joined,), geometry=geometry, source=SOURCE)
    recovered = silane_cleanup(graph, "after_ligation", joined, "Recover adapter-bearing cDNA for indexing", 15)
    index_source = "Published BACS Methods, PMC11541003 line 258, treated and control RNA library preparation"
    architecture = ("INFERRED standard NEBNext dual-index architecture (P5–i5–TruSeq Read 1 and "
                    "P7–i7–TruSeq Read 2; lib/illumina.py), drawn under the 2026-12-20 "
                    "standard-vendor-chemistry rule for the kit the Methods name. "
                    "The study does not report its index pair.")
    index_stock = graph.input("dual_index_stock", "One NEBNext 96 Unique Dual Index Primer Pair",
                              MaterialKind.MOLECULAR, source=index_source)
    i5_feature = feature("bacs.i5", "sample_index", "unknown",
                         note="E6440 i5 index; the study does not report its pair.")
    i7_feature = feature("bacs.i7", "sample_index", "unknown",
                         note="E6440 i7 index; the study does not report its pair.")
    i5_primer = Construct([Segment("P5 arm", P5, inferred=True),
                           Segment("i5 index", "N" * 8, placeholder=True, inferred=True,
                                   feature=i5_feature),
                           Segment("TruSeq Read 1 arm", TRUSEQ_READ1, inferred=True)],
                          name="INFERRED E6440 i5 primer")
    i7_primer = Construct([Segment("P7 arm", P7, inferred=True),
                           Segment("i7 index", "N" * 8, placeholder=True, inferred=True,
                                   feature=i7_feature),
                           Segment("TruSeq Read 2 arm", TRUSEQ_READ2, inferred=True)],
                          name="INFERRED E6440 i7 primer")
    i5 = graph.product("index_i5", "INFERRED E6440 i5 primer (P5–i5–Read 1)",
                       MaterialKind.OLIGO, state=i5_primer, inferred=True)
    i7 = graph.product("index_i7", "INFERRED E6440 i7 primer (P7–i7–Read 2)",
                       MaterialKind.OLIGO, state=i7_primer, inferred=True)
    graph.react("declare_index_components", "Identify the two primers in the same index pair",
                StepKind.GENERIC, ((index_stock, InputRole.TEMPLATE),), (i5, i7), changes_molecule=False,
                source=architecture)
    q5_source = "NEB 2023–24 Catalog and Technical Reference, PDF p. 173, M0544"
    master_mix = graph.input("q5_master_mix", "NEBNext Ultra II Q5 Master Mix",
                             MaterialKind.MOLECULAR, source=q5_source)
    q5 = graph.product("q5_polymerase", "Q5 polymerase component", MaterialKind.CATALYST)
    q5_nts = graph.product("q5_dntps", "Deoxynucleotides in the Q5 stock", MaterialKind.MOLECULAR)
    q5_buffer = graph.product("q5_buffer", "Q5 stock buffer containing magnesium",
                              MaterialKind.CONDITION)
    graph.react("declare_q5_components", "Identify the components supplied by one Q5 stock",
                StepKind.GENERIC, ((master_mix, InputRole.TEMPLATE),), (q5, q5_nts, q5_buffer),
                changes_molecule=False, source=q5_source)
    amplification_program = graph.input("index_pcr_program", "Source 10–12-cycle library PCR",
                                        MaterialKind.CONDITION, source=index_source)
    graph.declare_reviewed_scope((amplification_program.id,), index_source)
    retained_strand, = recovered.state.strands.values()
    r2_tail = revcomp(TRUSEQ_READ2)
    if not r2_tail.startswith(ADAPTER.top):
        raise ValueError("the printed cDNA adapter must be the 5′ part of the Read 2 complement")
    if not (RT_TAIL.top + RT_ARM.top) == TRUSEQ_READ1[-20:]:
        raise ValueError("the printed RT primer must be the 3′ end of TruSeq Read 1")
    body = (
        Segment("P5 arm", P5, inferred=True),
        Segment("i5 index", "N" * 8, placeholder=True, inferred=True, feature=i5_feature),
        Segment("TruSeq Read 1 5′ arm", TRUSEQ_READ1[:-20], inferred=True),
        *retained_strand.segs,
        Segment("TruSeq Read 2 arm completion", r2_tail[len(ADAPTER.top):], inferred=True),
        Segment("i7 index", "N" * 8, placeholder=True, inferred=True, feature=i7_feature),
        Segment("P7 arm", P7_RC, inferred=True),
    )
    product_view = Scene.duplex(body, label="INFERRED — indexed BACS control library (E6440 architecture)")
    product_view.junction("top", copied.name, UMI.name, "copied cDNA–UMI adapter boundary")
    pcr_preparation = deepcopy(product_view)
    pcr_preparation.strand(
        "retained first strand", retained_strand.segs,
        mod5=retained_strand.mod5, mod3=retained_strand.mod3,
        label="Original C3-blocked adapter-bearing cDNA, separate from the amplified duplex",
    )
    indexed = graph.product("indexed_cdna", "Dual-indexed control cDNA PCR preparation", MaterialKind.MOLECULAR,
                            state=pcr_preparation, inferred=True, source=SOURCE)
    graph.react("index_pcr", "Amplify the adapter-bearing cDNA with the dual-index primers",
                StepKind.PCR,
                ((recovered, InputRole.TEMPLATE), (i5, InputRole.STRUCTURAL),
                 (i7, InputRole.STRUCTURAL), (q5, InputRole.CATALYST),
                 (q5_nts, InputRole.STRUCTURAL), (q5_buffer, InputRole.CONDITION),
                 (amplification_program, InputRole.CONDITION)),
                (indexed,), geometry=StrandPCRGeometry(recovered.state, (
                    PCRStrandContact("strand", i7.id, i7_primer, len(ADAPTER.top)),),
                    statement="INFERRED — the 3′ end of the E6440 i7 primer (TruSeq Read 2) pairs with the "
                              "printed 22-base cDNA adapter. The i5 primer’s Read 1 3′ end repeats the "
                              "printed RT primer and therefore acts on the first copy."),
                source=index_source)
    ampure = graph.input("ampure", "0.8× AMPure XP cleanup of the indexed reaction",
                         MaterialKind.SELECTION, source=index_source)
    cleaned = graph.product("cleaned_indexed_cdna", "Recovered indexed control library",
                            MaterialKind.LIBRARY, state=product_view, inferred=True, source=index_source)
    cleanup_waste = graph.product("ampure_waste", "AMPure-separated fraction", MaterialKind.WASTE)
    graph.react("cleanup_indexed_cdna", "Purify the indexed cDNA", StepKind.CLEANUP,
                ((indexed, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)),
                (cleaned, cleanup_waste), source=index_source)
    graph.discard(cleanup_waste, "Outside the purified control library; recovery of the original "
                                 "C3-blocked strand is unassigned.")
    qubit = graph.product("qubit_sample", "Aliquot for Qubit dsDNA HS quantification",
                          MaterialKind.QC, state=cleaned.state)
    library = graph.product("sequencing_library", "Retained control library for sequencing",
                            MaterialKind.LIBRARY, state=cleaned.state, inferred=True)
    graph.react("allocate_qubit", "Separate a sample for final library quantitation",
                StepKind.SPLIT, ((cleaned, InputRole.TEMPLATE),), (library, qubit),
                changes_molecule=False, source=SOURCE)
    qubit_assay = graph.input("qubit_assay", "Qubit dsDNA HS Assay Kit", MaterialKind.CONDITION,
                              source=SOURCE)
    measured = graph.product("qubit_measurement", "Assayed control-library aliquot",
                              MaterialKind.QC, state=qubit.state)
    concentration = graph.product("qubit_concentration", "Measured control-library concentration",
                                  MaterialKind.CONDITION)
    graph.react("measure_qubit", "Measure purified control-library concentration by Qubit",
                StepKind.GENERIC, ((qubit, InputRole.TEMPLATE), (qubit_assay, InputRole.CONDITION)),
                (measured, concentration), changes_molecule=False, source=SOURCE)
    graph.mark_terminal(Terminal(measured.id, Disposition.QC, "Separate analytical sample."))
    graph.mark_terminal(Terminal(concentration.id, Disposition.UNRESOLVED,
                                 "Measured quantity and its use for loading remain open."))
    loading = graph.product("sequencing_allocation", "Purified control-library fraction allocated to the run",
                            MaterialKind.MOLECULAR, state=library.state, inferred=True)
    reserve = graph.product("untransferred_library", "Control-library stock outside the run allocation",
                            MaterialKind.MOLECULAR, state=library.state, inferred=True)
    graph.react("allocate_loading", "Allocate retained control library for sequencing", StepKind.SPLIT,
                ((library, InputRole.TEMPLATE),), (loading, reserve),
                changes_molecule=False, source=SOURCE)
    graph.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED,
                                 "The fraction transferred to the run is unassigned."))
    instrument = graph.input("nextseq", "Illumina NextSeq 2000", MaterialKind.CONDITION,
                             source=SOURCE)
    submitted = graph.product("loaded_library", "Retained control library at NextSeq acquisition",
                              MaterialKind.LIBRARY, state=library.state, inferred=True)
    graph.react("submit_library", "Send the retained library to NextSeq acquisition",
                StepKind.GENERIC, ((loading, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (submitted,), changes_molecule=False, source=SOURCE)
    graph.declare_reviewed_scope(("allocate_loading", instrument.id, "submit_library", submitted.id), SOURCE)
    final_library = Construct(body, name="INFERRED BACS control library")
    identifier, = feature_spans(final_library, (TRUSEQ["R2"],), {"Read 2": 6})
    if (identifier.feature.id, identifier.cycle_start, identifier.cycle_end) != ("cdna_umi", 1, 6):
        raise ValueError("Read 2 must start in the six-base cDNA adapter UMI")
    graph.sequence(submitted, SequencingPlan(
        library=final_library,
        primers=(TRUSEQ["R1"], TRUSEQ["I1"], TRUSEQ["I2"], TRUSEQ["R2"]),
        acquired_roles=("Read 1", "Read 2"),
        unassigned_roles=("Index 1 (i7)", "Index 2 (i5)"),
        read_lengths={"Read 1": 60, "Read 2": 60},
        deposited_reads=(ARCHIVE,),
        read_uses={"Read 1": "include", "Read 2": "extract_then_include"},
        limitation="Published NextSeq 2000 paired-end 60 bp run, with no PhiX added. "
                   "The matched HeLa total-RNA control GSM7979764 (SRR27276083) reports "
                   "two fixed 60-base mates. Run metadata gives no index cycles. "
                   "Both released human analysis workflows extract the UMI from the first six "
                   "bases of Read 2 after adapter trimming; fastp then merges the read mates before "
                   "alignment and UMI-aware deduplication. "
                   "The study names the dual-index PCR stock without reporting its pair or acquisition "
                   "of either index read. The P5/P7 index arms follow the standard E6440 architecture "
                   "and are inferred. Illumina’s NextSeq 1000/2000 compatibility bulletin lists cartridge "
                   "primers for its named library kits; the standard TruSeq sites shown are inferred.",
    ))
    graph.declare_reviewed_scope(
        ("adapted_control_rna", "rt_primer", "rt_nucleotides", "anneal_rt", "rt_enzyme", "rt_buffer", "rt_components",
         "copy_rna", "exoi", "remove_excess_primer", "exoi_edta", "quench_exoi", "rna_hydrolysis", "remove_rna",
         "hydrolysis_neutralizer", "neutralize_hydrolysis",
         "cdna", "before_ligation_beads", "before_ligation", "cdna_adapter", "ligase", "adapter_ligation_atp", "adapter_ligation_conditions", "cdna_adapter_heat",
         "prepare_cdna_adapter", "attach_cdna_adapter",
         "after_ligation_beads", "after_ligation", "dual_index_stock", "declare_index_components",
         "q5_master_mix", "declare_q5_components", "index_pcr", "ampure", "cleanup_indexed_cdna",
         "allocate_qubit", "qubit_assay", "measure_qubit", "sequencing_library"),
        SOURCE,
    )
    graph.add_source_item(SourceItem("indexing", "Dual-index PCR and read geometry",
                                     "The current NEB 11.0_6/26 and earlier 10.1_1/26 combined manuals "
                                     "confirm one primer pair per well. These editions do not establish "
                                     "the study-era revision or the study's well. The standalone guide "
                                     "(manuale6440.pdf) did not open during the earlier source check."))
    graph.cover_source_item(SourceCoverage(
        "indexing", "not applicable",
        reason="Reviewed 2026-12-21 under the 2026-12-20 standard-vendor-chemistry rule: E6440 primers are "
               "unmodified NEBNext dual-index primers (P5–i5–TruSeq Read 1, P7–i7–TruSeq Read 2). They are "
               "drawn as inferred standard architecture with unassigned eight-base indices. The published "
               "Methods (PMC11541003 line 258) and supplements do not report the study index pair or index "
               "acquisition; the page keeps both open."))
    return graph


def render_page():
    from chemdraw import protocol_graph_panels
    from protocol_views import SequencingReadout, SourceRead, assemble_page, deposited_read_layouts

    graph = protocol_graph().require_publishable()
    plan = graph.sequencing["loaded_library"]
    readout = SequencingReadout(
        "loaded_library",
        caption="INFERRED — untreated HeLa control library with E6440 dual-index arms; index pair unassigned",
        note="The drawn library is the untreated HeLa total-RNA control. Its RNA adapter, RT primer and "
             "UMI-bearing cDNA adapter are printed in the Methods; the P5/P7 index arms follow the standard "
             "E6440 architecture and are inferred. Read 2 starts in the six-base adapter UMI. "
             "Index reads and the study index pair are not reported.",
        reads=(
            SourceRead("Read 1", 60, "Copied RNA interval in cDNA orientation, starting after the RT-primer copy.",
                       "include"),
            SourceRead("Read 2", 60, "Six-base UMI, then the RNA-sense insert. The released workflows extract "
                       "the UMI after adapter trimming and merge the two mates.", "extract_then_include"),
        ),
        after_html=deposited_read_layouts(plan),
    )
    return assemble_page(graph, (
        head("BACS human control"),
        '<main class="wrap" data-protocol-complete="true"><h1>BACS human untreated control</h1>',
        info('<a href="https://doi.org/10.1038/s41592-024-02439-8">Xu et al. (2024)</a>. '
             'The untreated HeLa library provides a baseline for the U-to-C signature '
             'recorded in a separate 2-bromoacrylamide-treated BACS library. Both are prepared the same '
             'way after RNA 3′-adapter ligation.'),
        '<p class="research-notes"><a href="01_pending_review.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        AnnotationSlot.INTRO,
        '<h2>From the adapter-ligated RNA to the control library</h2>',
        AnnotationSlot.BEFORE_WORKFLOW,
        protocol_graph_panels(graph, collapse_precursors=True),
        readout,
        '<details><summary>Index primer contacts and read evidence</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        info(plan.limitation),
        info('The <a href="https://www.neb.com/products/e6440-nebnext-multiplex-oligos-for-illumina-96-unique-dual-index-primer-pairs">'
             'E6440 vendor index table</a> describes the nominal eight-base index members. '
             'NEB lists NextSeq Systems under its reverse-complement i5 workflow if Index 2 '
             'is acquired. This reference leaves study acquisition and the assigned indices open.'),
        info("Source: " + SOURCE + "."),
        '</details></main>',
    ), collapse_detail_views=True)


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("Adapter preparation consumes the first Silane eluate",
          graph.steps["prepare_cdna_adapter"].inputs[0].material, "before_ligation_eluate")
    check("Ligation consumes both pretreated components",
          tuple(port.material for port in graph.steps["attach_cdna_adapter"].inputs[:2]),
          ("preheated_cdna", "preheated_adapter"))
    check("Post-ligation cleanup consumes the joined cDNA", graph.steps["after_ligation"].inputs[0].material,
          "ligated_cdna")
    check("Index PCR consumes the second Silane eluate",
          graph.steps["index_pcr"].inputs[0].material, "after_ligation_eluate")
    check("The first strand survives RNA removal and UMI adapter ligation",
          graph.materials["ligated_cdna"].state.strands["strand"].segs[:3],
          graph.materials["rt_mixture"].state.strands["cDNA"].segs)
    check("Published page carries the publication marker", "data-protocol-complete=\"true\"" in render_page(), True)
    check.report()
