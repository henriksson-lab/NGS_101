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
from illumina import TRIM_SEEN_IN_READ1, TRIM_SEEN_IN_READ2, TRUSEQ_READ1, TRUSEQ_READ2
from page import head, info
from pcr import PCRGeometry, PrimerExtension
from protocol_graph import (AnnotationSlot, DepositedReadLayout, DetailView, Disposition, InputRole,
                            MaterialKind, ProtocolGraph, SequencingPlan, SourceItem, StepKind, Terminal)
from protocol_views import render_annotations

PAGE_FILE = "bacs.html"
SOURCE = "doi:10.1038/s41592-024-02439-8, Methods: BACS for Ψ detection and bioinformatic analysis"
RNA_ADAPTER = Segment("RNA-target adapter", TRIM_SEEN_IN_READ2[:19])
RT_ARM = Segment("Study RT primer", TRUSEQ_READ1[-19:])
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
    rt_oligo = graph.input("rt_primer", "Published 19-base BACS RT primer", MaterialKind.OLIGO,
                           state=strand("RT primer", (RT_ARM,), mod3="OH"))
    paired = Scene()
    paired.strand("RNA template", (rna_region, RNA_ADAPTER), mod3="SpC3")
    paired.anneal("RT primer", (RT_ARM,), to="RNA template",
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
    hybrid.anneal("cDNA", (RT_ARM, copied), to="RNA template",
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
    graph.react("prepare_cdna_adapter", "Heat the cDNA and adapter together, then cool on ice",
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
    index_stock = graph.input("dual_index_stock", "NEBNext 96 Unique Dual Index Primer Pairs",
                              MaterialKind.MOLECULAR, source=index_source)
    i5 = graph.product("index_i5", "i5 oligo component of the selected primer pair",
                     MaterialKind.OLIGO)
    i7 = graph.product("index_i7", "i7 oligo component of the selected primer pair",
                     MaterialKind.OLIGO)
    graph.react("declare_index_components", "Identify the two oligos supplied by one primer pair",
                StepKind.GENERIC, ((index_stock, InputRole.TEMPLATE),), (i5, i7), changes_molecule=False,
                source=index_source)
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
    copied_window = [
        replace(segment, top="XXXXXXXX", inferred=True) if segment.is_role_token()
        else replace(segment, inferred=True)
        for segment in retained_strand.segs
    ]
    product_view = Scene.duplex(
        [Segment("Unassigned left library arm", "XXXX", placeholder=True),
         *copied_window,
         Segment("Unassigned right library arm", "XXXX", placeholder=True)],
        label="INFERRED — representative full copy of the retained adapter-bearing cDNA",
    )
    product_view.note("top", "This conditional copy preserves the RT and ligated adapter "
                             "sequences. The six-base UMI stays next to the retained adapter. "
                             "Placeholder widths, full index arms and native PCR contacts remain open.")
    pcr_preparation = deepcopy(product_view)
    pcr_preparation.strand(
        "possible original adapter-bearing cDNA", retained_strand.segs,
        mod5=retained_strand.mod5, mod3=retained_strand.mod3,
        label="Possible retained cDNA template with its original ligated UMI adapter",
    )
    indexed = graph.product("indexed_cdna", "Dual-indexed control cDNA", MaterialKind.MOLECULAR,
                            state=pcr_preparation, inferred=True, source=SOURCE)
    graph.react("index_pcr", "Amplify with a unique dual-index pair for 10–12 cycles",
                StepKind.PCR,
                ((recovered, InputRole.TEMPLATE), (i5, InputRole.STRUCTURAL),
                 (i7, InputRole.STRUCTURAL), (q5, InputRole.CATALYST),
                 (q5_nts, InputRole.STRUCTURAL), (q5_buffer, InputRole.CONDITION),
                 (amplification_program, InputRole.CONDITION)),
                (indexed,), geometry=PCRGeometry.unavailable(
                    recovered.state, reason="The guide’s indexed primer pairs are supplied one pair "
                                            "per well. The BACS precursor carries its own ligated UMI "
                                            "adapter. Manufacturer kit geometry cannot assign the "
                                            "occupied footprints on that precursor or the study’s well."))
    template = Construct(retained_strand.segs, name="Actual retained adapter-bearing HeLa cDNA")
    first = PrimerExtension(
        template, Construct((Segment("Canonical Read 2 arm reference", TRUSEQ_READ2, inferred=True),)),
        len(ADAPTER.top),
        "The canonical arm reference pairs with the fixed segment of the ligated BACS cDNA adapter.",
        template_mod3=retained_strand.mod3,
    )
    later = PrimerExtension(
        first.product("Conditional first copy of the BACS cDNA"),
        Construct((Segment("Canonical Read 1 arm reference", TRUSEQ_READ1, inferred=True),)),
        len(RT_ARM.top),
        "The reciprocal reference footprint lies on the copy of the original published RT primer.",
    )
    for caption, contact in (("conditional founder contact", first), ("conditional daughter contact", later)):
        graph.annotate(DetailView("index_pcr", "INFERRED — " + caption,
                                  contact.statement + " Native E6440S primer orders and study well remain open.",
                                  state=contact.rows()))
    ampure = graph.input("ampure", "0.8× AMPure XP cleanup of the indexed reaction",
                         MaterialKind.SELECTION, source=index_source)
    cleaned = graph.product("cleaned_indexed_cdna", "Recovered indexed control library",
                            MaterialKind.LIBRARY, state=product_view, source=index_source)
    cleanup_waste = graph.product("ampure_waste", "AMPure-separated fraction", MaterialKind.WASTE)
    graph.react("cleanup_indexed_cdna", "Purify the indexed cDNA", StepKind.CLEANUP,
                ((indexed, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)),
                (cleaned, cleanup_waste), source=index_source)
    graph.discard(cleanup_waste, "Outside the purified control library.")
    qubit = graph.product("qubit_sample", "Aliquot for Qubit dsDNA HS quantification",
                          MaterialKind.QC, state=cleaned.state)
    library = graph.product("sequencing_library", "Retained control library for sequencing",
                            MaterialKind.LIBRARY, state=cleaned.state)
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
                            MaterialKind.MOLECULAR, state=library.state)
    reserve = graph.product("untransferred_library", "Control-library stock outside the run allocation",
                            MaterialKind.MOLECULAR, state=library.state)
    graph.react("allocate_loading", "Allocate retained control library for sequencing", StepKind.SPLIT,
                ((library, InputRole.TEMPLATE),), (loading, reserve),
                changes_molecule=False, source=SOURCE)
    graph.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED,
                                 "The fraction transferred to the run is unassigned."))
    instrument = graph.input("nextseq", "Illumina NextSeq 2000", MaterialKind.CONDITION,
                             source=SOURCE)
    submitted = graph.product("loaded_library", "Retained control library at NextSeq acquisition",
                              MaterialKind.LIBRARY, state=library.state)
    graph.react("submit_library", "Send the retained library to NextSeq acquisition",
                StepKind.GENERIC, ((loading, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (submitted,), changes_molecule=False, source=SOURCE)
    graph.declare_reviewed_scope(("allocate_loading", instrument.id, "submit_library", submitted.id), SOURCE)
    graph.sequence(submitted, SequencingPlan(
        acquired_roles=("Read 1", "Read 2"),
        read_lengths={"Read 1": 60, "Read 2": 60},
        deposited_reads=(ARCHIVE,),
        read_uses={
            "Read 1": "Trim the published adapter motifs and retain the insert mate.",
            "Read 2": "In the released human workflows, extract the six-base UMI from the "
                      "start of the trimmed mate before merging the two insert mates.",
        },
        limitation="Published NextSeq 2000 paired-end 60 bp run, with no PhiX added. "
                   "The matched HeLa total-RNA control GSM7979764 (SRR27276083) reports "
                   "two fixed 60-base mates. The archive lists two biological "
                   "mate files. Run metadata gives no index cycles or raw UMI coordinates. "
                   "Both released human analysis workflows extract the UMI from the first six "
                   "bases of Read 2 after adapter trimming. fastp then merges the read mates before "
                   "the downstream alignment and UMI-aware deduplication. "
                   "Raw UMI cycle coordinates and exact primer contacts remain open. The study names the dual-index PCR stock without specifying acquisition of either index read. "
                   "Illumina’s NextSeq 1000/2000 compatibility bulletin lists cartridge primers for its "
                   "named library kits. It does not assign a primer set or plate well to this control.",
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
                                     "the study-era revision or exact BACS primer footprints and run index assignment. "
                                     "The NEB protocol index distinguishes the standalone PCR and pooling guide from the product index spreadsheets. The standalone guide "
                                     "(manuale6440.pdf) did not open during this source check. "
                                      "The product guide gives a nominal eight-base i7 and eight-base i5 pair. "
                                     "Its expected i5 orientation depends on the instrument workflow. The defining "
                                     "Methods identify the stock without selecting a well or establishing that either "
                                     "of those index-read intervals was acquired." ))
    return graph


def render_page():
    from protocol_views import deposited_read_layouts
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing["loaded_library"]
    start = graph.materials["adapted_control_rna"]
    retained = Workflow(MolecularState(
        "Adapter-bearing untreated HeLa RNA", tuple(start.state.rows())), track_graph=False)
    for key, action, caption in (
        ("rt_mixture", "Copy the adapter-bearing RNA",
         "The RT primer contacts the fixed RNA adapter. Its extension carries the selected "
         "transcript interval into first-strand DNA."),
        ("before_ligation_eluate", "Recover the first-strand DNA",
         "RNA hydrolysis and physical cleanup leave the selected DNA strand with an available 3′ hydroxyl."),
        ("ligated_cdna", "Join the six-base UMI adapter to the cDNA",
         "The phosphorylated adapter seals onto the same first strand. Its random six-base region "
         "stays next to the RNA-derived interval."),
        ("loaded_library", "Amplify the adapted cDNA and recover the library",
         "The selected copy retains the UMI. The study used unique dual-index primers, "
         "and their occupied native footprints and index reads remain open."),
    ):
        state = graph.materials[key].state
        retained.react(action, state.rows(), name=action, note=caption)

    return "\n".join([
        head("BACS human control"), '<main class="wrap"><h1>BACS human untreated control</h1>',
        '<p><a href="01_pending_review.html">Research notes</a></p>',
        '<p>The untreated HeLa library provides a baseline for the U-to-C signature '
        'recorded in a separate treated BACS library.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec("Read 1", plan.read_lengths["Read 1"], "RNA-derived cDNA insert mate", "include"),
            read_spec("Read 2", plan.read_lengths["Read 2"],
                      "Six-base UMI at the start after adapter trimming, followed by insert sequence",
                      "extract_then_include"),
        ), "Published NextSeq 2000 setting and fixed stored lengths in HeLa total-RNA control SRR27276083."),
        '<p>The analysis extracts the UMI before merging the two insert mates. '
        'Raw UMI coordinates, index acquisition and exact primer landing remain open.</p>',
        '<h2>From the untreated RNA to the control library</h2>',
        workflow_panel(retained),
        '<details><summary>Full control-library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "loaded_library")), '</details>',
        '<details><summary>Concentration check, index stock and read evidence</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '<h2>Separate library concentration check</h2>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "qubit_measurement", stop_steps={"allocate_qubit"})),
        deposited_read_layouts(plan),
        info(plan.limitation),
        info('The <a href="https://www.neb.com/products/e6440-nebnext-multiplex-oligos-for-illumina-96-unique-dual-index-primer-pairs">'
             'E6440 vendor index table</a> describes the nominal eight-base index members. '
             'NEB lists NextSeq Systems under its reverse-complement i5 workflow if Index 2 '
             'is acquired. This reference leaves study acquisition and the assigned indices open.'),
        '</details>',
        "</main>",
    ])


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
          graph.materials["ligated_cdna"].state.strands["strand"].segs[:2],
          graph.materials["rt_mixture"].state.strands["cDNA"].segs)
    check("Private preview has no publication marker", "data-protocol-complete=" in render_page(), False)
    check.report()
