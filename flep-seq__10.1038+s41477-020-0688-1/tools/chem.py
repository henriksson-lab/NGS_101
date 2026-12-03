"""Private FLEP-seq preview of the source-defined RNA linker and RT handoff."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, workflow_from_protocol_graph, workflow_panel
from page import head, info
from pcr import PrimerExtension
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
OBLIGATIONS = (
    SourceItem("smarter", "Template switching and cDNA amplification", "Takara SMARTer PCR cDNA Synthesis Kit 634926, study-era revision"),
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
    ligation = AdapterLigationGeometry.known(
        "single-strand", ready, statement="Join the compatible RNA 3′-OH to the activated linker 5′ end.")
    ligated = Construct([*template, LINKER], name="RNA with covalently attached 3′ linker")
    joined = strand(ligated, mod3="NH2")
    joined.junction("strand", rna_region.name, LINKER.name, text="sealed RNA–linker junction")
    linked = graph.product("linked_rna", ligated.name, MaterialKind.MOLECULAR,
                           state=joined, chemical_state=ligated)
    excess = graph.product("ligation_remainders", "Free linker and other reaction components", MaterialKind.MOLECULAR)
    graph.react("ligate", "Ligate the preadenylated linker to the RNA 3′ end", StepKind.LIGATION,
                ((rna, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST)),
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
    extension = PrimerExtension(ligated, RT_PRIMER, len(LINKER),
                                "The exact primer 3′ footprint covers the linker body.", template_mod3="NH2")
    copied = extension.product("Primer-derived first-strand DNA, before modelling the switch")
    cdna = graph.product("first_strand", copied.name, MaterialKind.MOLECULAR,
                         state=strand(copied), chemical_state=copied)
    graph.react("rt_copy", "Extend the linker-bound primer during reverse transcription", StepKind.EXTENSION,
                ((purified, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)),
                (cdna,), geometry=extension)
    graph.mark_terminal(Terminal(cdna.id, Disposition.UNRESOLVED,
                                 "Preview ends within first-strand synthesis; subsequent switch, amplification and platform chemistry remain open."))
    graph.declare_reviewed_scope(
        ("rna", "linker", "ligase", "ligate", "zymo", "cleanup", "rt_primer", "rt", "rt_copy"), SOURCE,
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
        info("Private preview of the first-strand handoff. The RNA body and any native poly(A) are symbolic."),
        workflow_panel(workflow_from_protocol_graph(graph, "first_strand")),
        info("The defining Methods reports purified double-stranded cDNA as input to distinct MinION and Sequel II library preparations. Both platform protocols and the preceding switch and amplification require source review."),
        "</main>",
    ])


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("Ligation cleanup supplies the RT template", graph.steps["rt_copy"].inputs[0].material, "purified_rna")
    check("Tracked copy ends in an unresolved precursor",
          graph.terminals["first_strand"].disposition, Disposition.UNRESOLVED)
    check("No published endpoint marker", "data-protocol-complete=" in render_page(), False)
    check("All four delegated source obligations remain open",
          set(graph.source_items) - set(graph.source_coverage), {"smarter", "isoseq", "nanopore", "pacbio"})
    check.report()
