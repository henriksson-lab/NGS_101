"""Cusanovich 2018 two-round sci-ATAC chemistry, graph, and page."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] /
                       "sci-atac-seq__10.1126+science.aab1601" / "tools"))

import sciatac as S
from sciatac import indexed_transposome, pool_indexed_nuclei, seg, two_tagmented
from chemdraw import (Construct, complement_segments,
                      protocol_graph_panels, revcomp, workflow_from_protocol_graph, workflow_panel)
import illumina as il
import nextera as nx
from page import head, info
from end_combinations import (EndCombinationGeometry, EndProductGroup,
                              LoadedEnd, LoadedEndPool)
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (AnnotationSlot, DetailView, Highlight, InputRole, MaterialKind,
                            Disposition, MolecularRelation, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceDiscrepancy, StepKind, Terminal)
from protocol_views import (OligoEntry, OligoSection, ReadLayoutSection, SourceRead,
                            assemble_page)

PROTOCOL = S.SCI18
PAGE_FILE = "sci-atac-seq-2018.html"
SOURCE = ("10.1038/nature25981", PROTOCOL)
PCR_INDEX_NT = 10
SOURCE_P5_1 = "AATGATACGGCGACCACCGAGATCTACACCTCCATCGAGTCGTCGGCAGCGTC"
FINAL_LIBRARY = S.two_level_library(PROTOCOL, pcr_n=PCR_INDEX_NT, inferred=False)
PRIMERS = S.TWO_LEVEL_PRIMERS
READ_ROWS = (
    SourceRead("Read 1", "50", "genomic insert", "include"),
    SourceRead("Index 1 (i7)", "8 + 27 dark + 10", "Tagmentation B (T7) + PCR i7",
               "extract_and_demultiplex"),
    SourceRead("Index 2 (i5)", "8 + 21 dark + 10", "Tagmentation A (T5) + PCR i5",
               "extract_and_demultiplex"),
    SourceRead("Read 2", "50", "genomic insert", "include"),
)


def index_primer(end: str) -> Construct:
    platform, feature_segment, entry = (
        (il.P5, FINAL_LIBRARY.segments[1], nx.S5) if end == "P5"
        else (il.P7, FINAL_LIBRARY.segments[-2], nx.S7)
    )
    return Construct([
        seg(end, platform),
        seg(f"Second-round {end} index", "N" * PCR_INDEX_NT, "cbc",
            placeholder=True, feature=feature_segment.feature),
        seg(f"{end} entry sequence", entry),
    ], name=f"{end} index primer")


def gap_filled_fragment(tagmented) -> Construct:
    left = tagmented.strands["T5 end"].segs[:-2]
    right = tagmented.strands["T7 end"].segs[:-2]
    insert = S.gap_filled_fragment().get("genomic insert")
    return Construct([*left, insert, *complement_segments(right)],
                     name="Gap-filled T5/T7 fragment from the retained nuclei")


def protocol_graph() -> ProtocolGraph:
    protocol = PROTOCOL
    doi = SOURCE[0]
    source = "https://doi.org/" + doi
    graph = ProtocolGraph(protocol, authority=source)
    nuclei = graph.input(
        "nuclei", "fixed embryo nuclei, DAPI-sorted 2,500 per first-plate well",
        MaterialKind.BIOLOGICAL,
        state=Construct([seg("genomic DNA", "X" * 40, placeholder=True)]),
        primary=True)
    reviewed = ["nuclei"]
    p5_state, p7_state = index_primer("P5"), index_primer("P7")
    p5_sequence, p7_sequence = p5_state.top(), p7_state.top()
    p5_primer = PCRPrimer("P5 index primer", p5_sequence, anneal_nt=len(nx.S5))
    p7_primer = PCRPrimer("P7 index primer", p7_sequence, anneal_nt=len(nx.S7))
    transposome = graph.input(
        "indexed_transposomes", "indexed T5 and T7 transposomes",
        MaterialKind.ADAPTER, state=(indexed_transposome("T5"), indexed_transposome("T7")),
        chemical_state=LoadedEndPool(
            (LoadedEnd("T5", "".join(seg.top for seg in S.t5())),
             LoadedEnd("T7", "".join(seg.top for seg in S.t7()))), nx.ME))
    tn5 = graph.input("tn5", "Tn5 transposase", MaterialKind.CATALYST)
    tagment_conditions = graph.input(
        "tagment_conditions",
        "9 µl lysis buffer + 10 µl TD buffer (Illumina FC-121-1031) per well, "
        "1 µl of 2.5 µM indexed transposome, 55 °C 30 min", MaterialKind.CONDITION)
    tagmented = graph.product(
        "tagmented_fragments", "heterologous T5/T7 tagmentation products",
        MaterialKind.MOLECULAR, state=two_tagmented())
    t5_t5 = graph.product("t5_t5", "T5/T5 tagmentation product",
                          MaterialKind.MOLECULAR, state=S.tagmented_pair("T5", "T5"))
    t7_t7 = graph.product("t7_t7", "T7/T7 tagmentation product",
                          MaterialKind.MOLECULAR, state=S.tagmented_pair("T7", "T7"))
    graph.react("tagment", "Tagment nuclei in the first indexing plate",
                StepKind.TAGMENTATION,
                ((nuclei, InputRole.TEMPLATE),
                 (transposome, InputRole.STRUCTURAL),
                 (tn5, InputRole.CATALYST),
                 (tagment_conditions, InputRole.CONDITION)), (tagmented, t5_t5, t7_t7),
                geometry=EndCombinationGeometry(
                    (p5_primer, p7_primer),
                    (EndProductGroup("tagmented_fragments", (("T5", "T7"),), library_eligible=True),
                     EndProductGroup("t5_t5", (("T5", "T5"),), library_eligible=False),
                     EndProductGroup("t7_t7", (("T7", "T7"),), library_eligible=False)),
                    "index_pcr"),
                relations=(MolecularRelation.END_COMBINATIONS,))
    stop = graph.input("stop_buffer", "20 µl 40 mM EDTA + 1 mM spermidine, 37 °C 15 min",
                       MaterialKind.CONDITION)
    stopped = graph.product("stopped_fragments", "EDTA-stopped tagmented nuclei",
                            MaterialKind.MOLECULAR, state=tagmented.state)
    graph.react("stop_tagmentation", "Stop tagmentation with EDTA/spermidine",
                StepKind.QUENCHING,
                ((tagmented, InputRole.TEMPLATE), (t5_t5, InputRole.TEMPLATE),
                 (t7_t7, InputRole.TEMPLATE), (stop, InputRole.CONDITION)),
                (stopped,), changes_molecule=False)
    pooled, pool_reviewed = pool_indexed_nuclei(
        graph, stopped, prefix="round1", state=stopped.state,
        label="first-round indexed tagmented nuclei from other wells")
    sorter = graph.input(
        "second_sort", "DAPI re-stain; sort 25 nuclei per well into a second 96-well plate "
        "(4 plates per time point)", MaterialKind.SELECTION)
    redistributed = graph.product("redistributed_nuclei",
                                  "25 pooled nuclei per second-round well",
                                  MaterialKind.MOLECULAR, state=pooled.state)
    unsorted = graph.product("unsorted_nuclei",
                             "pooled nuclei not sorted into a second-round well",
                             MaterialKind.WASTE)
    graph.react("redistribute", "Re-sort pooled nuclei into second-round wells",
                StepKind.SAMPLING,
                ((pooled, InputRole.TEMPLATE), (sorter, InputRole.SELECTION)),
                (redistributed, unsorted), changes_molecule=False)
    graph.discard(unsorted, "not sorted into an assayed second-round well")
    decrosslink = graph.input(
        "reverse_crosslinking_buffer", "Prepared in-well reverse-crosslinking solution",
        MaterialKind.MOLECULAR)
    proteinase = graph.product("crosslink_proteinase", "Proteinase K within the prepared solution",
                               MaterialKind.CATALYST)
    condition = graph.product("crosslink_buffer", "EB and SDS within the same solution",
                              MaterialKind.CONDITION)
    graph.react("crosslink_mix_components", "Identify the co-present de-crosslinking reagents",
                StepKind.GENERIC, ((decrosslink, InputRole.TEMPLATE),), (proteinase, condition),
                changes_molecule=False)
    released = graph.product("released_fragments",
                             "de-cross-linked tagmented DNA in each second-round well",
                             MaterialKind.MOLECULAR, state=redistributed.state)
    graph.react("reverse_crosslink", "Reverse cross-links and digest protein in-well",
                StepKind.DEPROTEINIZATION,
                ((redistributed, InputRole.TEMPLATE), (proteinase, InputRole.CATALYST),
                 (condition, InputRole.CONDITION)),
                (released,))
    p5 = graph.input(
        "p5_index_primer", "second-round P5 index primer", MaterialKind.OLIGO,
        state=p5_state)
    p7 = graph.input(
        "p7_index_primer", "second-round P7 index primer", MaterialKind.OLIGO,
        state=p7_state)
    polymerase = graph.input(
        "pcr_polymerase", "Polymerase supplied by the reported Illumina Nextera PCR Master Mix",
        MaterialKind.CATALYST)
    bsa = graph.input("pcr_bsa", "Source BSA added before the opening PCR hold",
                      MaterialKind.CONDITION)
    prepared = graph.product("prepared_pcr", "Released DNA and both index primers in the prepared PCR",
                             MaterialKind.MOLECULAR, state=released.state)
    graph.react("assemble_pcr", "Prepare one PCR in each second-round well",
                StepKind.GENERIC, ((released, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                                   (p7, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                                   (bsa, InputRole.CONDITION)), (prepared,), changes_molecule=False)
    final = FINAL_LIBRARY
    filled = graph.product(
        "gap_filled_fragments", "gap-filled redistributed fragments",
        MaterialKind.MOLECULAR, state=gap_filled_fragment(prepared.state))
    graph.react("gap_fill", "Fill the 9-nt tagmentation gaps in the prepared PCR (72 °C, 3 min)",
                StepKind.EXTENSION,
                ((prepared, InputRole.TEMPLATE), (polymerase, InputRole.CATALYST)), (filled,))
    amplified = graph.product(
        "pcr_products", "indexed PCR products in each second-round well",
        MaterialKind.MOLECULAR, state=final)
    geometry = PCRGeometry.exact(
        filled.state, p5_primer, p7_primer,
        statement="Both Table S12 primers use the gap-filled T5/T7 entry arms and add their outer indexed tails.")
    copied = (p5_sequence + filled.state.top()[geometry.forward_hit.end:geometry.reverse_hit.start]
              + revcomp(p7_sequence))
    if copied != final.top():
        raise ValueError("The indexed sci-ATAC library must follow from its actual PCR precursor")
    graph.react("index_pcr", "Add second-round P5/P7 indices by PCR",
                StepKind.PCR,
                ((filled, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                 (p7, InputRole.STRUCTURAL),
                 (polymerase, InputRole.CATALYST)), (amplified,),
                geometry=geometry, relations=(MolecularRelation.PCR_PRODUCT,))
    other_wells = graph.input("other_pcr_wells", "Indexed products from other PCR wells",
                              MaterialKind.MOLECULAR, primary=True)
    pooled = graph.product("pcr_well_pool", "Pooled products from the PCR wells",
                           MaterialKind.MOLECULAR, state=final)
    graph.react("pool_pcr_wells", "Pool all PCR wells before column cleanup", StepKind.POOL,
                ((amplified, InputRole.TEMPLATE),(other_wells, InputRole.TEMPLATE)),
                (pooled,), changes_molecule=False)
    aliquots = tuple(graph.product(f"column_{number}_input", f"PCR pool aliquot for column {number}",
                                   MaterialKind.MOLECULAR, state=final) for number in range(1,5))
    graph.react("split_columns", "Divide the PCR pool across four Zymo DCC-5 columns",
                StepKind.SPLIT, ((pooled, InputRole.TEMPLATE),), aliquots, changes_molecule=False)
    column_targets = []
    eluates = []
    for number, aliquot in enumerate(aliquots, 1):
        prefix = f"column_{number}"
        supply = graph.input(prefix + "_supply", f"Zymo DCC-5 column {number}", MaterialKind.SELECTION)
        eluate = graph.product(prefix + "_eluate", f"Recovered DNA from column {number}",
                               MaterialKind.MOLECULAR, state=final)
        excluded = graph.product(prefix + "_waste", "Excluded column fractions", MaterialKind.WASTE)
        graph.react(prefix + "_cleanup", f"Purify the aliquot on column {number}", StepKind.CLEANUP,
                    ((aliquot, InputRole.TEMPLATE),(supply, InputRole.SELECTION)), (eluate, excluded))
        graph.discard(excluded, "Excluded by column purification; recovery remains open.")
        column_targets.extend((prefix + "_supply", prefix + "_cleanup"))
        eluates.append(eluate)
    grouped = graph.product("pooled_column_eluates", "Combined eluates from four columns",
                            MaterialKind.MOLECULAR, state=final)
    graph.react("pool_column_eluates", "Recombine the four recovered column fractions",
                StepKind.POOL, tuple((eluate, InputRole.TEMPLATE) for eluate in eluates),
                (grouped,), changes_molecule=False)
    beads = graph.input("cleanup", "Agencourt AMPure beads", MaterialKind.SELECTION)
    library = graph.product("cleaned_library", "AMPure-cleaned indexed library", MaterialKind.LIBRARY, state=final)
    cleanup_waste = graph.product("cleanup_waste", "AMPure supernatant and washes", MaterialKind.WASTE)
    graph.react("cleanup_library", "Clean the combined column eluates with AMPure beads", StepKind.CLEANUP,
                ((grouped, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (library, cleanup_waste))
    graph.discard(cleanup_waste, "Excluded by bead purification; composition remains open.")
    load_source = "Published Cusanovich et al. 2018 Methods, pooled library cleanup and sequencing."
    retained = graph.product("retained_timepoint_library", "Cleaned time-point library stock",
                             MaterialKind.LIBRARY, state=final)
    aliquot = graph.product("bioanalyzer_aliquot", "Independent BioAnalyzer DNA 7500 aliquot",
                            MaterialKind.QC)
    graph.react("allocate_bioanalyzer", "Withdraw a sample from the cleaned pool",
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (retained, aliquot),
                changes_molecule=False, source=load_source)
    assay = graph.input("bioanalyzer_assay", "Agilent BioAnalyzer DNA 7500 kit",
                        MaterialKind.CONDITION, source=load_source)
    readout = graph.product("bioanalyzer_readout", "Analytical library quality result", MaterialKind.QC)
    molarity = graph.product("library_molarity", "Estimated library concentration", MaterialKind.CONDITION)
    graph.react("measure_library", "Assess concentration and quality", StepKind.GENERIC,
                ((aliquot, InputRole.TEMPLATE), (assay, InputRole.CONDITION)), (readout, molarity),
                changes_molecule=False, source=load_source)
    graph.mark_terminal(Terminal(readout.id, Disposition.QC, "Independent analytical material."))
    contribution = graph.product("sequencing_contribution", "Selected time-point library contribution",
                                 MaterialKind.LIBRARY, state=retained.state)
    stock = graph.product("untransferred_timepoint_library", "Untransferred time-point library stock, if any",
                          MaterialKind.LIBRARY, state=retained.state, inferred=True)
    graph.react("allocate_contribution", "Select an equimolar library contribution", StepKind.SPLIT,
                ((retained, InputRole.TEMPLATE), (molarity, InputRole.CONDITION)), (contribution, stock),
                changes_molecule=False, source=load_source)
    graph.mark_terminal(Terminal(stock.id, Disposition.UNRESOLVED, "Untransferred stock fate remains open."))
    peer_library_class = Construct(
        list(contribution.state), name="Shared four-barcode architecture; independent time-point libraries",
    )
    peers = graph.input("other_timepoint_libraries", "Qualified contributions from the other two time points",
                        MaterialKind.LIBRARY, state=peer_library_class, source=load_source)
    pool = graph.product("sequencing_pool", "Equimolar pool of three time points",
                         MaterialKind.LIBRARY, state=final)
    graph.react("pool_timepoints", "Pool the three time points", StepKind.POOL,
                ((contribution, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)), (pool,),
                changes_molecule=False, source=load_source)
    condition = graph.input("nextseq_loading", "1.5 pM NextSeq loading", MaterialKind.CONDITION,
                            source=load_source)
    library = graph.product("library", "Loaded 2018 sci-ATAC-seq library pool",
                            MaterialKind.LIBRARY, state=final)
    graph.react("prepare_loading", "Prepare the pool for NextSeq acquisition",
                StepKind.GENERIC, ((pool, InputRole.TEMPLATE), (condition, InputRole.CONDITION)),
                (library,), changes_molecule=False, source=load_source)
    graph.declare_reviewed_scope(("allocate_bioanalyzer", assay.id, "measure_library",
                                  "allocate_contribution", peers.id, "pool_timepoints",
                                  condition.id, "prepare_loading"), load_source)
    run_primers = PRIMERS
    graph.sequence(library, SequencingPlan(
        library=final, primers=run_primers,
        acquired_roles=tuple(p.role for p in run_primers),
        read_lengths={"Read 1": 50, "Read 2": 50}))
    reviewed.extend([
        "indexed_transposomes", "tn5", "tagment_conditions", "tagment",
        "stop_buffer", "stop_tagmentation", *pool_reviewed,
        "second_sort", "redistribute", "reverse_crosslinking_buffer",
        "reverse_crosslink", "crosslink_mix_components", "pcr_bsa", "assemble_pcr", "prepared_pcr", "gap_fill", "p5_index_primer",
        "p7_index_primer", "pcr_polymerase", "index_pcr", "other_pcr_wells", "pool_pcr_wells",
        "split_columns", *column_targets, "pool_column_eluates", "cleanup",
        "cleanup_library", "library",
    ])
    graph.declare_reviewed_scope(reviewed, source)
    graph.annotate(Highlight(
        "tagment", "Which Tn5 products enter the library",
        "The T5/T7 end pair supplies both second-round PCR primer sites. "
        "T5/T5 and T7/T7 products remain in the stopped mixture before pooling. "
        "The end-combination check establishes primer-site assignments only."))
    graph.annotate(SourceDiscrepancy(
        "assemble_pcr", "Nextera PCR Master Mix catalogue discrepancy",
        (
            SourceClaim("Cusanovich et al. 2018, Collection of sci-ATAC-seq data",
                        "The Methods label Nextera PCR Master Mix FC-121-1012."),
            SourceClaim("Illumina 15027987 v01 p. 25, Kit Contents",
                        "FC-121-1012 is the 96-index kit. NPM is a component of the DNA Library Prep Kit."),
            SourceClaim("Amini et al. 2014, PCR indexing",
                        "The cited predecessor uses FC-121-1012 indexing primers and lists NPM under FC-121-1031."),
        ),
        "Use the study's NPM reagent name and the locally printed Table S12 primers.",
        "The period vendor guide and the cited predecessor distinguish the index kit from NPM.",
        "The actual master-mix catalogue number and formulation used in the 2018 study remain unassigned.",
    ))
    graph.annotate(Highlight(
        "library", "Scope of the cited custom sequencing method",
        "Amini et al. describe custom 51-base paired-end reads on HiSeq 2000. "
        "The 2018 sci-ATAC-seq Methods report NextSeq with 50 bases from each biological end. "
        "Its Table S12 supplies the study primer structures. The complete acquired index recipe remains open.",
    ))
    graph.annotate(DetailView(
        "tagmented_fragments", "Retained first-round fragment",
        "The T5/T7 product carries first-round indexing at both ends before gap fill."))
    return graph.require_publishable()


def oligo_section() -> OligoSection:
    """Source-specific oligos, assembled from local choices and canonical adapters."""
    rows = [
        OligoEntry("T5 indexed transposon", tuple(S.t5())),
        OligoEntry("T7 indexed transposon", tuple(S.t7())),
        OligoEntry("pMENTS", (seg("ME'", nx.ME_RC, "me"),), mods="5Phos"),
        OligoEntry("Read 1", (seg("extension A", S.R1_EXT, "r1"), seg("ME", nx.ME, "me"))),
        OligoEntry("Read 2", (seg("extension B", S.R2_EXT, "r1"), seg("ME", nx.ME, "me"))),
        OligoEntry("P5 PCR primer", tuple(index_primer("P5"))),
        OligoEntry("P7 PCR primer", tuple(index_primer("P7"))),
    ]
    return OligoSection("Key oligos", tuple(rows))


def render_page() -> str:
    graph = protocol_graph()
    preamble = (f'<div class="wrap" data-protocol-complete="true"><h1>{PROTOCOL} '
                f'&mdash; combinatorial single-cell chromatin accessibility</h1>\n'
                + info(f'Defining source: <a href="https://doi.org/{SOURCE[0]}">'
                       f'doi:{SOURCE[0]}</a>.'))
    note = ("Read 1 and Read 2 each map 50 bases from opposite ends of the genomic insert. "
            "The inner T5 and T7 tags identify the tagmentation well. The outer i5 and i7 "
            "indexes identify the PCR well. Both well assignments identify the cell. "
            "Table S12 supports the barcode and dark-cycle spacing shown here. "
            "The complete acquired index recipe remains open.")
    return assemble_page(graph, [
        head(f"{PROTOCOL} library chemistry"), preamble,
        '<p>This workflow follows the published two-round assay on '
        '<i>Drosophila melanogaster</i> embryos.</p>',
        '<p><a href="01_sci-atac-seq-2018.html">Research notes</a></p>',
        '<h2>From tagmented chromatin to the second-round indexed library</h2>',
        '<p>Indexed Tn5 creates first-round junctions. Nuclei are pooled and '
        'redistributed to a second plate. Gap filling preserves both entry '
        'arms on the selected T5/T7 fragment, and PCR adds the outer indexes. '
        'Same-end products remain part of the earlier mixture.</p>',
        '<p>The study calls its reagent Nextera PCR Master Mix. The catalogue '
        'number printed in Methods identifies an index kit in the period vendor guide.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "pcr_products", omit_unchanged=frozenset({"stop_tagmentation"})),
            caption="From first-round tagmentation through second-round indexing"),
        '<details><summary>Full nuclei preparation, indexing and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Source discrepancies and full oligo orders</summary>',
        AnnotationSlot.INTRO, oligo_section(), AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        ReadLayoutSection("library", READ_ROWS, note),
        '</section></div>',
    ], collapse_detail_views=True)


def selftest() -> None:
    from checks import Check
    check = Check()
    # Cusanovich et al. 2018 Supplementary Table S12, P5_1_PCR_Primer.
    check("P5_1_PCR_Primer", il.P5 + "CTCCATCGAG" + nx.S5, SOURCE_P5_1)
    check("the published ten-base PCR indices are established in the construct",
          [(s.name, s.inferred) for s in FINAL_LIBRARY
           if s.name in ("PCR i5", "PCR i7'")],
          [("PCR i5", False), ("PCR i7'", False)])
    graph = protocol_graph()
    check("same-end products enter the same transposition stop as T5/T7",
          tuple(port.material for port in graph.steps["stop_tagmentation"].inputs
                if port.role == InputRole.TEMPLATE),
          ("tagmented_fragments", "t5_t5", "t7_t7"))
    page = render_page()
    before_readout, readout = page.split('<section id="sequencing-readout"', 1)
    check("sequencing readout follows the last producer diagram",
          ("Prepare the pool for NextSeq acquisition" in before_readout,
           'class="chem-reaction-label"' in readout), (True, False))
    check("one final library diagram marks each identifier once",
          (readout.count('class="chem-panel"'),
           readout.count("^ cell barcode · tagmentation A"),
           readout.count("^ cell barcode · tagmentation B"),
           readout.count("^ cell barcode · PCR i5"),
           readout.count("^ cell barcode · PCR i7")),
          (1, 1, 1, 1, 1))
    check.report()
