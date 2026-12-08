"""Private MPE-seq preview of the recovered DNA and adapter-ready handoff."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import complement_segments, Scene, Segment, workflow_from_protocol_graph, workflow_panel
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from page import head, info
from pcr import PCRGeometry
from protocol_model import role
from protocol_views import render_annotations
from protocol_graph import AnnotationSlot, DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceItem, StepKind, Terminal

PAGE_FILE = "mpe-seq.html"
TITLE = "MPE-seq — library preparation from recovered chromatin DNA"
SOURCE = "Ishii et al., PNAS 2015, Preparation of Sequencing Libraries; correction 10.1073/pnas.1916397116"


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
                 (repair_nt, InputRole.STRUCTURAL)), (repaired,), source=end_it_reference)
    recovered = cleanup(graph, "post_repair", repaired, "Two 16 µL Buffer EB elutions")
    klenow = graph.input("klenow", "Klenow exo− polymerase", MaterialKind.CATALYST)
    datp = graph.input("datp", "dATP", MaterialKind.MOLECULAR)
    tailed = graph.product("tailed", "Representative dA-tailed duplex fragment",
                           MaterialKind.MOLECULAR, state=fragment(recovered.state))
    graph.react("tail", "Add opposite 3′ dA overhangs", StepKind.TAILING,
                ((recovered, InputRole.TEMPLATE), (klenow, InputRole.CATALYST),
                 (datp, InputRole.STRUCTURAL)), (tailed,))
    adapter_input = cleanup(graph, "post_tail", tailed, "Two 10 µL Buffer EB elutions")
    comparison = reported_adapter_end(
        "TruSeq adapter compatibility reference", kind="cohesive", polarity="3-prime",
        terminal_sequence="T", substrate_scenes=(adapter_input.state,), inferred=True,
        statement="The source ligates TruSeq adapters to dA-tailed DNA. The inferred 3′ dT "
                  "shows the compatible end class. Native adapter stock and junction remain open.",
    )
    adapter_stock = Scene()
    adapter_stock.strand("TruSeq stock", [role("Historical donor order and terminal state unassigned")])
    adapter = graph.input("adapter", "TruSeq adapter, exact version unassigned", MaterialKind.ADAPTER,
                          state=adapter_stock)
    ligase = graph.input("ligase", "Quick T4 DNA Ligase in Quick ligase buffer", MaterialKind.CATALYST)
    insert, top_tail = adapter_input.state.strands["top"].segs
    _, bottom_tail = adapter_input.state.strands["bottom"].segs
    opposite_fill, = complement_segments((bottom_tail,))
    junction_region = (
        Segment("Paired base opposite the retained lower-strand dA", opposite_fill.top, inferred=True),
        insert,
        top_tail,
    )
    adapted_dna = Scene.duplex([
        Segment("Unassigned adapter-derived arm A", "XXX...XXX", placeholder=True),
        *junction_region,
        Segment("Unassigned adapter-derived arm B", "XXX...XXX", placeholder=True),
    ], label="INFERRED — doubly ligated fragment, adapter arm sequences unassigned")
    adapted_dna.note("top", "Both insert-side dA bases are retained in this inferred "
                     "successful product. The adapter bodies and exact sealed geometry remain open.")
    ligated = graph.product("ligated", "Selected adapter-ligated DNA", MaterialKind.MOLECULAR,
                            state=adapted_dna, inferred=True)
    graph.react("ligate", "INFERRED — attach TruSeq adapters to the dA-tailed fragment",
                StepKind.LIGATION,
                ((adapter_input, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (ligated,), geometry=AdapterLigationGeometry.unavailable(
                     "The source names TruSeq adapter and Quick Ligase. The retained dA substrate "
                     "is established by the reported Klenow tailing reaction. The exact TruSeq order, "
                     "historical kit and sealed junction remain open.", adapter_input.state, adapter.state))
    graph.annotate(DetailView("ligate", "INFERRED — compatible adapter-end comparison",
                          comparison.statement, comparison))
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
    pcr_view = Scene()
    pcr_view.strand("PCR daughter", [role("Unassigned copied arm A"), *junction_region,
                                    role("Unassigned copied arm B")],
                    label="Representative amplified genomic DNA")
    opposite = complement_segments(junction_region)
    genomic_complement = next(part for part in opposite if part.name == insert.name + "'")
    pcr_view.anneal("Amplified genomic complement", opposite, to="PCR daughter",
                    pair=(genomic_complement.name, insert.name))
    pcr_view.strand("Original adapter-bearing strand", pcr_input.state.strands["top"].segs,
                    label="Independent possible original molecule in the PCR mixture")
    amplified = graph.product("amplified", "Amplified sequencing library family",
                              MaterialKind.MOLECULAR, state=pcr_view, inferred=True)
    graph.react("pcr", "Amplify the selected sequencing library for nine cycles", StepKind.PCR,
                ((pcr_input, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                 (nucleotides, InputRole.STRUCTURAL), (buffer, InputRole.CONDITION),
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
        acquired_roles=("Read 1", "Read 2"),
        read_lengths={"Read 1": 50, "Read 2": 50}, read_length_basis="minimum",
        read_uses={"Read 1": "Map the first 50 bases to locate one genomic fragment end.",
                   "Read 2": "Map the first 50 bases to locate the opposite end of the same fragment."},
        limitation="Ishii et al. report paired-end HiSeq 2000/2500 reads with at least "
                   "50 bases per end. GEO GSM1692816 links a matching J1 mouse MPE-seq "
                   "replicate to HiSeq 2000 run SRR2034489, which has a mean of 200 deposited "
                   "bases per paired spot. The study "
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
        'inputs, MinElute workup and QIAquick gel recovery; exact adapter and seal remain open.')
    graph.declare_reviewed_scope(
        ('post_pcr_elution_buffer', 'final_gel_elution_buffer'),
        SOURCE + ', published SI, Preparation of Sequencing Libraries, post-PCR and final gel Buffer EB elutions.')
    graph.add_source_item(SourceItem(
        "remaining_library", "Study-era TruSeq and qPCR stock identities and downstream geometry",
        "The published SI names the TruSeq adapter and primer mix without assigning their orders. "
        "The period TruSeq DNA Sample Preparation Guide 15026486 Rev. C does not identify "
        "which kit supplied the adapter to this custom workflow. The qPCR reagent orders, "
        "native primer contacts and exact read structure remain open. The End-It reference "
        "supports 5′ phosphorylation and blunt repair; the study does not identify its lot.",
    ))
    return graph


def render_page():
    from seqprimers import unresolved_read_content_table

    graph = protocol_graph()
    plan = graph.sequencing['library']
    readout = unresolved_read_content_table(
        plan.library, plan.limitation, plan.read_lengths, plan.acquired_roles,
        declared_only=True, read_uses=plan.read_uses, read_length_basis=plan.read_length_basis,
    )
    return "".join((head(TITLE), '<main class="wrap"><h1>' + TITLE + '</h1>',
                    info(SOURCE), '<p><a href="01_mpe_seq.html">Research notes</a></p>',
                    '<h2>Sequencing readout</h2>', readout,
                    '<h2>From chromatin fragments to the recovered DNA library</h2>',
                    workflow_panel(workflow_from_protocol_graph(graph, "library")),
                    render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
                    '<details><summary>Independent library concentration measurement</summary>',
                    workflow_panel(workflow_from_protocol_graph(
                        graph, "qpcr_assayed", stop_steps={"qpcr_split"}),
                        caption="Analytical concentration measurement", reference=True),
                    '</details>', "</main>"))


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
    check.report()
