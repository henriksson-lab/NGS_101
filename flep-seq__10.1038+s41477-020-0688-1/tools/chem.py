"""Private FLEP-seq preview of the source-defined RNA linker and RT handoff."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, revcomp, workflow_from_protocol_graph, workflow_panel
from page import head, info
from pcr import PCRGeometry, PrimerExtension
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SourceItem, StepKind, Terminal
from protocol_model import role
from rt import SMART_HANDLE

PAGE_FILE = "flep-seq.html"
SOURCE = "Jia et al., Nature Plants (2020), doi:10.1038/s41477-020-0688-1, Methods, Adapter ligation and cDNA synthesis"
LINKER = Segment("RNA 3′ linker body", "CTGTAGGCACCATCAAT")
RT_PRIMER = Construct([
    Segment("Replacement RT primer 5′ tail", SMART_HANDLE + "AC"),
    Segment("Replacement RT primer linker-binding end", "ATTGATGGTGCCTACAG"),
], name="Replacement SMART CDS Primer II A")
AMPLIFICATION_SOURCE = "Jia et al., Nature Plants (2020), Methods, Library construction and sequencing using Nanopore and PacBio"
SMARTER_REFERENCE = "Clontech SMARTer PCR cDNA Synthesis Kit 634926, PT4097-1 v040114, pp. 3, 5–6 and 10–12"
SWITCH_HANDLE = Segment("SMARTer II A disclosed handle", SMART_HANDLE + "AC", inferred=True)

OBLIGATIONS = (
    SourceItem("smarter", "Study-specific switch junction and cDNA amplification",
               SMARTER_REFERENCE + "; study kit revision, switch terminal bases and PCR geometry unresolved"),
    SourceItem("isoseq", "PCR cycle optimization", "PacBio Iso-Seq Template Preparation for Sequel Systems PN 101-070-200 Version 05"),
    SourceItem("nanopore", "MinION library assembly", "Oxford Nanopore SQK-LSK109 1D Lambda Control Experiment protocol"),
    SourceItem("pacbio", "Sequel II library assembly", "PacBio SMRTbell Template Prep Kit 1.0-SPv3 protocol"),
)


def strand(construct, *, mod5="", mod3=""):
    sc = Scene()
    sc.strand("strand", list(construct), label=construct.name, mod5=mod5, mod3=mod3)
    return sc


def protocol_graph():
    graph = ProtocolGraph("FLEP-seq", authority=SOURCE, representation="published_instance")
    # This token includes any native poly(A) when present. Its length and bases
    # are unspecified, and the same linker geometry applies without a tail.
    rna_region = role("captured RNA to its native 3′ end")
    template = Construct([rna_region], name="Compatible chromatin-bound RNA")
    rna = graph.input("rna", "rRNA-depleted chromatin-bound RNA", MaterialKind.MOLECULAR,
                      state=strand(template, mod3="OH"), primary=True)
    linker = Construct([LINKER], name="Activated 3′ linker")
    adapter = graph.input("linker", linker.name, MaterialKind.ADAPTER,
                          state=strand(linker, mod5="rApp", mod3="NH2"), source=SOURCE)
    ligase = graph.input("ligase", "Truncated T4 RNA ligase 2 K227Q", MaterialKind.CATALYST)
    ready = Scene()
    ready.strand("rna", list(template), label=template.name, mod3="OH")
    ready.strand("linker", [LINKER], label=linker.name, mod5="rApp", mod3="NH2")
    ready.ligation_end("rna", rna_region.name, kind="single-strand", polarity="3-prime", owner="substrate")
    ready.ligation_end("linker", LINKER.name, kind="single-strand", polarity="5-prime", owner="adapter")
    heat = graph.input("ligation_preheat", "65 °C for 5 minutes, then cool on ice", MaterialKind.CONDITION)
    prepared = graph.product("heated_rna_linker", "RNA and unligated linker after joint preheating",
                             MaterialKind.MOLECULAR, state=ready)
    graph.react("preheat_ligation", "Heat RNA with linker before adding ligase",
                StepKind.THERMAL_TREATMENT,
                ((rna, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL), (heat, InputRole.CONDITION)),
                (prepared,))
    ligation = AdapterLigationGeometry.known(
        "single-strand", ready, statement="Join the compatible RNA 3′-OH to the activated linker 5′ end.")
    ligated = Construct([*template, LINKER], name="RNA with covalently attached 3′ linker")
    joined = strand(ligated, mod3="NH2")
    joined.junction("strand", rna_region.name, LINKER.name, text="sealed RNA–linker junction")
    linked = graph.product("linked_rna", ligated.name, MaterialKind.MOLECULAR,
                           state=joined, chemical_state=ligated)
    excess = graph.product("ligation_remainders", "Free linker and other reaction components", MaterialKind.MOLECULAR)
    graph.react("ligate", "Ligate the preadenylated linker to the RNA 3′ end", StepKind.LIGATION,
                ((prepared, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST)),
                (linked, excess), geometry=ligation)
    cleanup = graph.input("zymo", "Zymo RNA Clean & Concentrator-5", MaterialKind.CONDITION)
    purified = graph.product("purified_rna", "Recovered linker-bearing RNA", MaterialKind.MOLECULAR,
                             state=joined, chemical_state=ligated)
    removed = graph.product("cleanup_waste", "Physically separated cleanup fraction", MaterialKind.WASTE)
    graph.react("cleanup", "Recover linker-bearing RNA after ligation", StepKind.CLEANUP,
                ((linked, InputRole.TEMPLATE), (excess, InputRole.TEMPLATE), (cleanup, InputRole.CONDITION)),
                (purified, removed))
    graph.discard(removed, "Source purification separates the recovered eluate; partition is unquantified.")

    primer = graph.input("rt_primer", RT_PRIMER.name, MaterialKind.OLIGO, state=RT_PRIMER, source=SOURCE)
    rt = graph.input("rt", "Reverse transcriptase from the named SMARTer kit", MaterialKind.CATALYST)
    switch_order = Construct([SWITCH_HANDLE, Segment("Undisclosed switching end", "N" * 6,
                                                    placeholder=True)],
                             name="Inferred SMARTer II A reference")
    switch = graph.input("switch_oligo", switch_order.name, MaterialKind.OLIGO,
                         state=strand(switch_order), source=SMARTER_REFERENCE, inferred=True)
    extension = PrimerExtension(ligated, RT_PRIMER, len(LINKER),
                                "The exact primer 3′ footprint covers the linker body.", template_mod3="NH2")
    copied = extension.product("Primer-derived first-strand DNA, before modelling the switch")
    cdna = graph.product("first_strand", copied.name, MaterialKind.MOLECULAR,
                         state=strand(copied), chemical_state=copied)
    graph.react("rt_copy", "Extend the linker-bound primer during reverse transcription", StepKind.EXTENSION,
                ((purified, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)),
                (cdna,), geometry=extension)
    switched = Construct([
        *copied, role("Switch junction and additional bases unresolved"),
        Segment("Copied SMARTer reference handle", revcomp(SWITCH_HANDLE.top), inferred=True),
    ], name="Inferred switched first-strand cDNA")
    switched_cdna = graph.product("switched_cdna", switched.name, MaterialKind.MOLECULAR,
                                  state=strand(switched), chemical_state=switched, inferred=True)
    # This stage references the catalyst already present during RT.
    graph.react("switch_copy", "INFERRED — copy the SMARTer handle within the same RT reaction",
                StepKind.EXTENSION,
                ((cdna, InputRole.TEMPLATE), (switch, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)),
                (switched_cdna,), reason="Kit reference supports the switched class; the switch "
                                         "junction and study kit revision remain unresolved.")
    pilot = graph.product("pilot_cdna", "cDNA aliquot for PCR cycle optimization",
                          MaterialKind.MOLECULAR, state=strand(switched))
    production = graph.product("production_cdna", "Remaining cDNA for production PCR",
                                MaterialKind.MOLECULAR, state=strand(switched))
    graph.react("allocate_cdna", "Separate cycle-optimization cDNA from the remaining stock",
                StepKind.SPLIT, ((switched_cdna, InputRole.TEMPLATE),), (pilot, production),
                source=AMPLIFICATION_SOURCE)

    # The source assigns a range-finding PCR, gel recovery and a TA cloning
    # quality check to the pilot, separate from the remaining cDNA.
    graph.mark_terminal(Terminal(pilot.id, Disposition.QC,
                                 "Pilot PCR, gel purification, TA cloning and Sanger QC."))
    primer = graph.input("cdna_pcr_primer", "Inferred SMARTer PCR Primer II A species",
                         MaterialKind.OLIGO, inferred=True, source=SMARTER_REFERENCE)
    polymerase = graph.input("production_polymerase", "Production PCR polymerase",
                             MaterialKind.CATALYST)
    amplified = graph.product("amplified_cdna", "Amplified double-stranded cDNA",
                              MaterialKind.MOLECULAR)
    graph.react("cdna_pcr", "Amplify the remaining cDNA using the optimized cycle count",
                StepKind.PCR,
                ((production, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL),
                 (polymerase, InputRole.CATALYST)), (amplified,),
                geometry=PCRGeometry.unavailable(
                    strand(switched), symmetric_species=True,
                    reason="The historical kit names one PCR primer species. Its study-specific "
                           "sequence, occupied sites and cycle count remain open."),
                source=AMPLIFICATION_SOURCE)
    for i in (1, 2):
        cleanup = graph.input(f"cdna_beads_{i}", "VAHTS DNA Clean Beads (N411)",
                              MaterialKind.CONDITION)
        recovered = graph.product(f"recovered_cdna_{i}", "Recovered double-stranded cDNA",
                                  MaterialKind.MOLECULAR)
        excluded = graph.product(f"excluded_cdna_{i}", "Excluded cleanup fraction",
                                 MaterialKind.WASTE)
        graph.react(f"cdna_cleanup_{i}", f"Purify double-stranded cDNA with beads, pass {i}",
                    StepKind.CLEANUP, ((amplified, InputRole.TEMPLATE),
                                       (cleanup, InputRole.CONDITION)),
                    (recovered, excluded), source=AMPLIFICATION_SOURCE)
        graph.discard(excluded, "Excluded in source bead cleanup.")
        amplified = recovered
    graph.mark_terminal(Terminal(amplified.id, Disposition.UNRESOLVED,
                                 "Input to separate platform preparations. Their protocols remain open."))
    graph.declare_reviewed_scope(
        ("allocate_cdna", "cdna_pcr", "cdna_cleanup_1", "cdna_cleanup_2"), AMPLIFICATION_SOURCE,
    )
    graph.declare_reviewed_scope(("switch_oligo", "switch_copy"), SMARTER_REFERENCE)
    graph.declare_reviewed_scope(
        ("rna", "linker", "ligation_preheat", "preheat_ligation", "ligase", "ligate", "zymo", "cleanup", "rt_primer", "rt", "rt_copy"), SOURCE,
    )
    for item in OBLIGATIONS:
        graph.add_source_item(item)
    return graph


def render_page():
    graph = protocol_graph()
    return "\n".join([
        head("FLEP-seq"), '<main class="wrap"><h1>FLEP-seq</h1>',
        '<p><a href="01_flep_seq.html">Research notes</a></p>',
        info(SOURCE),
        info("Private preview through production cDNA cleanup. INFERRED — the displayed switch handle "
             "is from the historical SMARTer kit manual. The RNA body, any native poly(A), "
             "and the switch junction are symbolic."),
        workflow_panel(workflow_from_protocol_graph(graph, "recovered_cdna_2")),
        info("The defining Methods reports purified double-stranded cDNA as input to distinct MinION and Sequel II library preparations. The study-specific switch junction, primer contacts, and both platform protocols remain under review."),
        "</main>",
    ])


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("Ligation cleanup supplies the RT template", graph.steps["rt_copy"].inputs[0].material, "purified_rna")
    check("Purified double-stranded cDNA remains an unresolved platform precursor",
          graph.terminals["recovered_cdna_2"].disposition, Disposition.UNRESOLVED)
    check("No published endpoint marker", "data-protocol-complete=" in render_page(), False)
    check("All four delegated source obligations remain open",
          set(graph.source_items) - set(graph.source_coverage), {"smarter", "isoseq", "nanopore", "pacbio"})
    check.report()
