"""Private MPE-seq preview of the recovered DNA and adapter-ready handoff."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, feature, workflow_from_protocol_graph, workflow_panel
from adapter_ligation import AdapterLigationGeometry
from illumina import INDEX1_PRIMER, P7_RC, STEM, STEM_COMPLEMENT, TRUSEQ_P5_FULL, TRUSEQ_READ1
from page import head, info
from pcr import PCRGeometry
from protocol_graph import DepositedReadLayout, Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceCoverage, SourceItem, StepKind, Terminal
import seqprimers as sp

PAGE_FILE = "mpe-seq.html"
TITLE = "MPE-seq — library preparation from recovered chromatin DNA"
SOURCE = "Ishii et al., PNAS 2015, Preparation of Sequencing Libraries; correction 10.1073/pnas.1916397116"
MPE_DEPOSIT = "https://www.ncbi.nlm.nih.gov/sra/SRR2034489"
PCR_PRIMER_EXCEPTIONS = {
    "estimate_concentration": "The SI states only that library concentration was estimated by "
                              "quantitative PCR. It names no qPCR kit or primers; this analytical "
                              "measurement does not supply material to the library.",
    "pcr": "The SI names 1.25 µL TruSeq primer mix (the TruSeq DNA PCR Primer Cocktail). Illumina "
           "documents that the cocktail anneals to the ligated adapter ends but does not print its "
           "ordered oligos (Adapter Sequences #1000000002694 v01 lists none).",
}


def fragment(previous=None):
    """Selected duplex with unknown insert and, after tailing, opposing 3′ dA overhangs."""
    tailed = previous is not None
    if tailed:
        insert, = previous.strands["top"].segs
        opposite, = previous.strands["bottom"].segs
    else:
        insert = Segment("genomic insert", "N" * 20, placeholder=True)
        opposite = Segment("opposite genomic strand", "N" * 20, placeholder=True)
    tail = Segment("3′ dA overhang", "A")
    scene = Scene()
    scene.strand("top", [insert, tail] if tailed else [insert], label="Repaired DNA fragment", mod5="P")
    scene.anneal("bottom", [opposite, tail] if tailed else [opposite], to="top",
                 pair=(opposite.name, insert.name), unpaired=(tail.name,) if tailed else (),
                 label="Opposite strand", mod5="P")
    if tailed:
        for strand in ("top", "bottom"):
            scene.ligation_end(strand, tail.name, kind="cohesive", polarity="3-prime", owner="substrate")
    return scene


TRUSEQ_REFERENCE = ('Illumina Adapter Sequences #1000000002694 v01, February 2016, pp. 17 and 19. '
                    'Shared intervals of the historical TruSeq DNA HT and LT/v1/v2 stock families.')


def truseq_arms():
    universal = [
        Segment("P5 arm of the universal adapter",
                TRUSEQ_P5_FULL[:-len(TRUSEQ_READ1)], inferred=True),
        Segment("Shared universal fork", TRUSEQ_READ1[:-(len(STEM_COMPLEMENT) + 1)], inferred=True),
        Segment("Universal stem", STEM_COMPLEMENT, inferred=True),
        Segment("Adapter 3′ dT", TRUSEQ_READ1[-1], inferred=True),
    ]
    indexed = [
        Segment("Indexed stem", INDEX1_PRIMER[:len(STEM)], inferred=True),
        Segment("Shared indexed fork", INDEX1_PRIMER[len(STEM):], inferred=True),
        Segment("Study sample index (unassigned)", "N" * 6, placeholder=True, inferred=True,
                feature=feature("mpe_seq.i7", "sample_index", "unknown")),
        Segment("P7 arm of the indexed adapter", P7_RC, inferred=True),
    ]
    return universal, indexed


def truseq_adapter():
    universal, indexed = truseq_arms()
    scene = Scene()
    scene.strand("universal", universal, label="INFERRED — universal arm of the shared TruSeq fork")
    scene.anneal("indexed", indexed, to="universal", pair=(indexed[0].name, universal[-2].name),
                 unpaired=tuple(segment.name for segment in indexed[1:]),
                 label="INFERRED — indexed arm of the shared TruSeq fork")
    scene.ligation_end("universal", universal[-1].name,
                       kind="cohesive", polarity="3-prime", owner="adapter")
    return scene


def ligated_reference(substrate):
    universal, indexed = truseq_arms()
    insert, top_tail = substrate.strands["top"].segs
    opposite, bottom_tail = substrate.strands["bottom"].segs
    scene = Scene()
    scene.strand("top", [*universal, insert, top_tail, *indexed],
                 label="INFERRED — successful TruSeq ligation")
    scene.anneal("bottom", [*universal, opposite, bottom_tail, *indexed],
                 to="top", pair=(opposite.name, insert.name),
                 unpaired=tuple(segment.name for segment in (*universal[:2], *indexed[1:])),
                 label="INFERRED — opposite strand of the forked library")
    for strand, body, tail in (("top", insert, top_tail), ("bottom", opposite, bottom_tail)):
        scene.junction(strand, universal[-1].name, body.name, "Adapter-to-insert seal")
        scene.junction(strand, tail.name, indexed[0].name, "Insert-to-adapter seal")
    return scene


def cleanup(graph, key, material, elution, *, selection="MinElute column"):
    column = graph.input(key + "_column", selection, MaterialKind.SELECTION, source=SOURCE)
    buffer = graph.input(key + "_elution_buffer", elution, MaterialKind.CONDITION, source=SOURCE)
    kept = graph.product(key + "_eluate", "Recovered DNA eluate", MaterialKind.MOLECULAR,
                         state=material.state)
    waste = graph.product(key + "_waste", "Removed column fraction", MaterialKind.WASTE)
    graph.react(key, "Recover DNA with " + selection, StepKind.CLEANUP,
                ((material, InputRole.TEMPLATE), (column, InputRole.SELECTION),
                 (buffer, InputRole.CONDITION)), (kept, waste), source=SOURCE)
    graph.discard(waste, "Removed by column purification. Exact composition unresolved.")
    return kept


def recover_gel_slice(graph, key, material, column, elution):
    gel = graph.input(key + "_agarose", "2% agarose gel", MaterialKind.SELECTION)
    band = graph.product(key + "_slice", "DNA-bearing 200–600 bp gel slice",
                         MaterialKind.MOLECULAR, state=material.state)
    excluded = graph.product(key + "_excluded", "Gel regions outside the selected interval",
                             MaterialKind.WASTE)
    graph.react(key + "_select", "Excise the approximately 200–600 bp gel region",
                StepKind.SELECTION, ((material, InputRole.TEMPLATE), (gel, InputRole.SELECTION)),
                (band, excluded), changes_molecule=False)
    graph.discard(excluded, "Excluded by the published gel-size selection.")
    return cleanup(graph, key, band, elution, selection=column)


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    source = graph.input("digested_dna", "Purified DNA from MPE-treated mouse chromatin",
                         MaterialKind.MOLECULAR, primary=True)
    sample = graph.product("library_input", "100 ng purified DNA for library preparation",
                           MaterialKind.MOLECULAR)
    rest = graph.product("remaining_dna", "Any unallocated recovered DNA", MaterialKind.MOLECULAR)
    graph.react("allocate", "Allocate the reported 100 ng library input",
                StepKind.SPLIT, ((source, InputRole.TEMPLATE),), (sample, rest),
                changes_molecule=False)
    graph.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED, "Any balance remains outside this route."))
    end_it_reference = ('Epicentre End-It DNA End-Repair Kit EPILIT153 Rev. A, August 2012, '
                        'Introduction and Kit Contents. Exact study stock revision is unassigned.')
    end_it = graph.input("end_it", "Epicentre End-It DNA End-Repair Kit", MaterialKind.MOLECULAR)
    repair_enzyme = graph.product("end_it_enzyme", "End-Repair Enzyme Mix", MaterialKind.CATALYST)
    repair_buffer = graph.product("end_it_buffer", "End-Repair reaction buffer", MaterialKind.CONDITION)
    repair_atp = graph.product("end_it_atp", "ATP contribution from the kit", MaterialKind.MOLECULAR)
    repair_nt = graph.product("end_it_dntps", "dNTP contribution from the kit", MaterialKind.MOLECULAR)
    graph.react("end_it_components", "Identify the complementary supplies of the End-It kit",
                StepKind.GENERIC, ((end_it, InputRole.TEMPLATE),),
                (repair_enzyme, repair_buffer, repair_atp, repair_nt),
                changes_molecule=False, source=end_it_reference)
    graph.declare_reviewed_scope(("end_it_components",), end_it_reference)
    repaired = graph.product("repaired", "End-repaired representative 5′-phosphorylated blunt DNA",
                             MaterialKind.MOLECULAR, state=fragment())
    graph.react("end_repair", "Repair the selected DNA fragments", StepKind.END_REPAIR,
                ((sample, InputRole.TEMPLATE), (repair_enzyme, InputRole.CATALYST),
                 (repair_buffer, InputRole.CONDITION), (repair_atp, InputRole.STRUCTURAL),
                 (repair_nt, InputRole.NUCLEOTIDES)), (repaired,), source=end_it_reference)
    recovered = cleanup(graph, "post_repair", repaired, "Two 16 µL Buffer EB elutions")
    klenow = graph.input("klenow", "Klenow exo− polymerase", MaterialKind.CATALYST)
    datp = graph.input("datp", "dATP", MaterialKind.MOLECULAR)
    tailed = graph.product("tailed", "Representative dA-tailed duplex fragment",
                           MaterialKind.MOLECULAR, state=fragment(recovered.state))
    graph.react("tail", "Add opposite 3′ dA overhangs", StepKind.TAILING,
                ((recovered, InputRole.TEMPLATE), (klenow, InputRole.CATALYST),
                 (datp, InputRole.NUCLEOTIDES)), (tailed,))
    adapter_input = cleanup(graph, "post_tail", tailed, "Two 10 µL Buffer EB elutions")
    adapter = graph.input("adapter", "TruSeq adapter with inferred shared insert-proximal arms",
                          MaterialKind.ADAPTER, state=truseq_adapter(), source=TRUSEQ_REFERENCE,
                          inferred=True)
    ligase = graph.input("ligase", "Quick T4 DNA Ligase in Quick ligase buffer", MaterialKind.CATALYST)
    adapted_dna = ligated_reference(adapter_input.state)
    ligated = graph.product("ligated", "Selected forked adapter-ligated DNA",
                            MaterialKind.MOLECULAR, state=adapted_dna, inferred=True)
    graph.react("ligate", "INFERRED — seal the shared TruSeq forks to the dA-tailed fragment",
                StepKind.LIGATION,
                ((adapter_input, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (ligated,), geometry=AdapterLigationGeometry.known(
                     "cohesive", adapter_input.state, adapter.state,
                     statement="The SI names TruSeq adapters. The vendor table for TruSeq DNA "
                               "LT/HT adapters gives the forked universal and indexed orders. The "
                               "paired stem places the adapter dT opposite each retained dA. The "
                               "study's index member is unassigned."))
    purified = cleanup(graph, "post_ligation", ligated, "Two 20 µL Buffer EB elutions")
    concentrated = graph.product("concentrated_ligated_dna", "Concentrated adapter-ligated DNA",
                                 MaterialKind.MOLECULAR, state=purified.state)
    concentrator = graph.input("speedvac", "SpeedVac", MaterialKind.CONDITION)
    graph.react("reduce_volume", "Reduce eluate volume before electrophoresis", StepKind.GENERIC,
                ((purified, InputRole.TEMPLATE), (concentrator, InputRole.CONDITION)),
                (concentrated,), changes_molecule=False)
    selected = recover_gel_slice(graph, "initial_gel", concentrated,
                                 "QIAquick column", "50 µL Buffer EB elution")
    assay = graph.product("qpcr_aliquot", "Analytical material for qPCR concentration estimate",
                          MaterialKind.QC, state=selected.state)
    stock = graph.product("preparative_stock", "Recovered DNA stock for production PCR",
                          MaterialKind.MOLECULAR, state=selected.state)
    graph.react("qpcr_split", "Separate the analytical qPCR aliquot from the production stock",
                StepKind.SPLIT, ((selected, InputRole.TEMPLATE),), (assay, stock),
                changes_molecule=False)
    estimate = graph.product("qpcr_estimate", "Analytical library concentration estimate",
                             MaterialKind.CONDITION)
    qpcr_forward = graph.input("qpcr_forward", "Analytical forward priming role",
                               MaterialKind.OLIGO, inferred=True)
    qpcr_reverse = graph.input("qpcr_reverse", "Analytical reverse priming role",
                               MaterialKind.OLIGO, inferred=True)
    qpcr_enzyme = graph.input("qpcr_enzyme", "Analytical amplification catalyst",
                              MaterialKind.CATALYST, inferred=True)
    assayed = graph.product("qpcr_assayed", "Material used for the concentration estimate",
                            MaterialKind.QC)
    graph.react("estimate_concentration", "Estimate library concentration by qPCR",
                StepKind.PCR, ((assay, InputRole.TEMPLATE), (qpcr_forward, InputRole.STRUCTURAL),
                               (qpcr_reverse, InputRole.STRUCTURAL), (qpcr_enzyme, InputRole.CATALYST)),
                (estimate, assayed), source=SOURCE,
                geometry=PCRGeometry.unavailable(assay.state,
                    reason="The source reports qPCR for the concentration estimate. "
                           "The analytical reagent identities, primer sites and amplified products remain open."))
    graph.mark_terminal(Terminal(assayed.id, Disposition.QC, "Source qPCR estimates library input concentration."))
    pcr_input = graph.product("pcr_input", "qPCR-adjusted production PCR input",
                              MaterialKind.MOLECULAR, state=selected.state)
    remaining = graph.product("remaining_preparative_stock", "Any stock outside the PCR allocation",
                              MaterialKind.MOLECULAR, state=selected.state)
    graph.react("allocate_pcr_input", "Use the concentration estimate to allocate production PCR input",
                StepKind.SPLIT, ((stock, InputRole.TEMPLATE), (estimate, InputRole.CONDITION)),
                (pcr_input, remaining), changes_molecule=False, source=SOURCE)
    graph.mark_terminal(Terminal(remaining.id, Disposition.UNRESOLVED, "Remainder and fate are unassigned."))
    mix = graph.input("pcr_mix", "1.25 µL of TruSeq primer mix", MaterialKind.MOLECULAR,
                      source=SOURCE)
    forward = graph.product("pcr_forward", "Forward primer component, exact order unassigned",
                            MaterialKind.OLIGO)
    reverse = graph.product("pcr_reverse", "Reverse primer component, exact order unassigned",
                            MaterialKind.OLIGO)
    graph.react("pcr_components", "Identify primer components from the same TruSeq mix",
                StepKind.GENERIC, ((mix, InputRole.TEMPLATE),), (forward, reverse), changes_molecule=False)
    master_mix = graph.input("pcr_master_mix", "25 µL of 2× KAPA master mix", MaterialKind.MOLECULAR,
                             source=SOURCE)
    polymerase = graph.product("pcr_enzyme", "Polymerase contribution of the KAPA mix",
                               MaterialKind.CATALYST)
    nucleotides = graph.product("pcr_dntps", "Nucleotides from the same KAPA mix",
                                MaterialKind.MOLECULAR, inferred=True)
    buffer = graph.product("pcr_buffer", "Buffer from the same KAPA mix",
                           MaterialKind.CONDITION, inferred=True)
    graph.react("pcr_master_mix_components", "Identify contributions of one KAPA mix",
                StepKind.GENERIC, ((master_mix, InputRole.TEMPLATE),), (polymerase, nucleotides, buffer),
                source=SOURCE, changes_molecule=False)
    salt = graph.input("pcr_salt", "60 mM tetramethylammonium chloride", MaterialKind.CONDITION,
                       source=SOURCE)
    thermal_program = graph.input("pcr_program", "50 µL PCR. Initial 45 s at 98 °C, nine cycles of 15 s at 98 °C, "
                                  "30 s at 60 °C and 45 s at 72 °C, 2 °C/s ramp, then 5 min at 72 °C",
                                  MaterialKind.CONDITION, source=SOURCE)
    graph.declare_reviewed_scope((mix.id, "pcr_components", master_mix.id, "pcr_master_mix_components",
                                  salt.id, thermal_program.id), SOURCE)
    original = pcr_input.state.strands["top"]
    pcr_view = Scene.duplex(original.segs, label="INFERRED — duplex copied across the shared TruSeq arms")
    pcr_view.note("top", "One successful PCR daughter copies the template end to end. "
                         "The distal primer and index structure remains open. Original forked "
                         "templates can remain in the PCR mixture.")
    amplified = graph.product("amplified", "Amplified library family and possible original templates",
                              MaterialKind.MOLECULAR, state=pcr_view, inferred=True)
    graph.react("pcr", "Amplify the selected sequencing library for nine cycles", StepKind.PCR,
                ((pcr_input, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                 (nucleotides, InputRole.NUCLEOTIDES), (buffer, InputRole.CONDITION),
                 (salt, InputRole.CONDITION), (thermal_program, InputRole.CONDITION)), (amplified,),
                geometry=PCRGeometry.unavailable(pcr_input.state,
                    reason="The source specifies the TruSeq primer mix. Exact primer orders and native contacts remain open."))
    amplified_clean = cleanup(graph, "post_pcr", amplified, "Two 15 µL Buffer EB elutions")
    gel_product = recover_gel_slice(graph, "final_gel", amplified_clean,
                                    "MinElute column", "Two 10 µL Buffer EB elutions")
    library = graph.product("library", "Standard MPE-seq sequencing library", MaterialKind.LIBRARY,
                            state=gel_product.state)
    run_source = "Ishii et al., published Sequencing and Mapping (PMC4500276)"
    instrument = graph.input("hiseq", "Illumina HiSeq 2000 or 2500",
                             MaterialKind.CONDITION, source=run_source)
    graph.react("load", "Submit the recovered library for paired-end sequencing", StepKind.GENERIC,
                ((gel_product, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (library,), changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope(("hiseq",), run_source)
    graph.sequence(library, SequencingPlan(
        library=Construct(library.state.strands["top"].segs, name="TruSeq-family MPE-seq library"),
        primers=tuple(sp.TRUSEQ[key] for key in ("R1", "I1", "R2")),
        acquired_roles=("Read 1", "Read 2"), unassigned_roles=("Index 1 (i7)",),
        read_lengths={"Read 1": 50, "Read 2": 50}, read_length_basis="minimum",
        deposited_reads=(DepositedReadLayout("SRR2034489", (("Read 1", 100), ("Read 2", 100)),
                                              MPE_DEPOSIT),),
        read_uses={"Read 1": "include", "Read 2": "include"},
        limitation="Ishii et al. report paired-end HiSeq 2000/2500 reads with at least "
                   "50 bases per end. GEO GSM1692816 links a matching J1 mouse MPE-seq "
                   "replicate to HiSeq 2000 run SRR2034489, which retains two fixed 100-base mates. The study "
                   "aligned the first 50 bases of each mate, and the GEO record specifies "
                   "3′ trimming for 100-base reads. Actual cycle masks and primer geometry "
                   "remain open."))
    graph.declare_reviewed_scope((
        "speedvac", "reduce_volume", "initial_gel_agarose", "initial_gel_select",
        "initial_gel_column", "initial_gel", "final_gel_agarose", "final_gel_select",
        "final_gel_column", "final_gel", "load", "library",
    ), SOURCE + ", published SI, Preparation of Sequencing Libraries and Sequencing and Mapping")
    graph.declare_reviewed_scope((
        "qpcr_split", "qpcr_forward", "qpcr_reverse", "qpcr_enzyme", "estimate_concentration",
        "allocate_pcr_input", "pcr", "post_pcr_column", "post_pcr",
    ), SOURCE + ", Preparation of Sequencing Libraries, analytical qPCR and preparative PCR")
    graph.declare_reviewed_scope(
        ('digested_dna',),
        SOURCE + ', published Methods, Digestion with MPE-Fe(II), and SI Cell Culture and Isolation of Nuclei.')
    graph.declare_reviewed_scope(
        ('allocate', 'end_it', 'end_repair', 'post_repair', 'post_repair_column', 'post_repair_elution_buffer'),
        SOURCE + ', published SI, Preparation of Sequencing Libraries, 100 ng input and End-It/MinElute workup.')
    graph.declare_reviewed_scope(
        ('klenow', 'datp', 'tail', 'post_tail', 'post_tail_column', 'post_tail_elution_buffer'),
        SOURCE + ', published SI, Preparation of Sequencing Libraries, Klenow dA-tailing and MinElute workup.')
    graph.declare_reviewed_scope(
        ('adapter', 'ligase', 'ligate', 'post_ligation', 'post_ligation_column',
         'post_ligation_elution_buffer', 'initial_gel_elution_buffer'),
        SOURCE + ', published SI, Preparation of Sequencing Libraries, named TruSeq and Quick Ligase '
        'inputs and workup. ' + TRUSEQ_REFERENCE)
    graph.declare_reviewed_scope(
        ('post_pcr_elution_buffer', 'final_gel_elution_buffer'),
        SOURCE + ', published SI, Preparation of Sequencing Libraries, post-PCR and final gel Buffer EB elutions.')
    graph.add_source_item(SourceItem(
        "remaining_library", "Study-era TruSeq and qPCR stock identities and downstream geometry",
        "The published SI names the TruSeq adapter and primer mix without assigning their orders. "
        "TruSeq HT and LT/v1/v2 share the depicted insert-proximal fork. The study leaves "
        "the historical kit, well, complete orders and indexes unassigned. The analytical qPCR "
        "inputs, full occupied PCR and sequencing contacts, and run cycle masks remain open.",
    ))
    graph.cover_source_item(SourceCoverage(
        "remaining_library", "modelled", "library",
        reason="Reviewed 2026-12-21: published SI Preparation of Sequencing Libraries (PMC4500276 and "
               "the journal-paginated eScholarship copy) names TruSeq adapters, Quick ligation, qPCR "
               "quantification, 2x KAPA master mix with 1.25 uL TruSeq primer mix and paired-end HiSeq. "
               "Under the 2026-12-20 vendor-chemistry rule the standard TruSeq DNA LT/HT adapter "
               "orders (Illumina Adapter Sequences #1000000002694 v01, pp. 17 and 19) are drawn as "
               "inferred. The index member, the unprinted primer-cocktail orders and the analytical "
               "qPCR reagents remain unassigned and are labelled on the page."))
    return graph


def render_page():
    from protocol_views import SequencingReadout, assemble_page, deposited_read_layouts

    graph = protocol_graph().require_publishable()
    plan = graph.sequencing['library']
    start = graph.materials["post_tail_eluate"]
    retained = Workflow(MolecularState("dA-tailed DNA recovered from MPE-cleaved chromatin",
                                       tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ("ligated", "INFERRED — attach the TruSeq adapter forks",
         "An adapter dT pairs opposite each dA. Each fork brings the P5/Read 1 arm to one end "
         "and the Read 2/index/P7 arm to the other. The study index member is unassigned."),
        ("initial_gel_eluate", "Keep the 200–600 bp adapter-ligated fragments",
         "Gel selection supplies the production stock. A separate qPCR aliquot sets the PCR input."),
        ("amplified", "Amplify the selected library",
         "Fully double-stranded copies span the adapter ends. The primer-cocktail orders are not published."),
        ("library", "Recover the final library by a second gel selection",
         "The two reads locate opposite ends of one chromatin-derived DNA fragment."),
    ):
        output = graph.materials[key]
        retained.react(title, output.state.rows(), name=output.label, note=caption)
    return assemble_page(graph, (
        head(TITLE), '<main class="wrap" data-protocol-complete="true"><h1>' + TITLE + '</h1>',
        '<p>MPE-seq cleaves chromatin with methidiumpropyl-EDTA–Fe(II) and sequences both ends of the '
        'released DNA fragments to map nucleosome positions and linker DNA. '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info(SOURCE),
        info("INFERRED — the study names TruSeq adapters and the TruSeq primer mix. The adapter "
             "arms are drawn from Illumina's published TruSeq DNA adapter orders. The sample index "
             "member and the cocktail primer orders are unassigned."),
        '<h2>From recovered chromatin DNA to the sequencing library</h2>',
        workflow_panel(retained),
        SequencingReadout(
            "library", caption="INFERRED — TruSeq-family MPE-seq library with standard primer contacts.",
            note="Read 1 and Read 2 each start at one end of the same chromatin-derived fragment. "
                 "The study aligned the first 50 bases of each mate to locate both ends."),
        deposited_read_layouts(plan, "J1 MPE-seq 20 min replicate 2"),
        '<details><summary>Full adapter preparation, selection and amplification</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "library", stop_steps={"post_repair"})),
        '</details>',
        '<details><summary>Allocation, end repair and dA tailing of recovered chromatin DNA</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "post_tail_eluate")),
        '</details>',
        '<details><summary>Independent library concentration measurement</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "qpcr_assayed", stop_steps={"qpcr_split"}),
            caption="Analytical concentration measurement", reference=True),
        '</details>',
        '<p class="research-notes"><a href="01_mpe_seq.html">Research notes</a></p></main>'))


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("End repair uses the allocated 100 ng sample", graph.steps["end_repair"].inputs[0].material,
          "library_input")
    check("Tailing receives purified end-repaired DNA", graph.steps["tail"].inputs[0].material,
          "post_repair_eluate")
    check("Ligation receives the purified tailed DNA", graph.steps["ligate"].inputs[0].material,
          "post_tail_eluate")
    for name in ("ligated", "amplified"):
        arms = graph.materials[name].state.strands["top"].segs
        check(name + " retains the shared TruSeq intervals around the genomic DNA",
              ("".join(segment.top for segment in arms[1:4]),
               "".join(segment.top for segment in arms[6:8])),
              (TRUSEQ_READ1, INDEX1_PRIMER))
    check.report()
