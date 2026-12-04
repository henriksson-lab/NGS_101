"""Private BACS preview of the human untreated-control cDNA library handoff."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Scene, Segment, feature, workflow_from_protocol_graph, workflow_panel
from illumina import TRIM_SEEN_IN_READ1
from page import head, info
from pcr import PCRGeometry
from protocol_graph import InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceItem, StepKind
from protocol_model import role

PAGE_FILE = "bacs.html"
SOURCE = "doi:10.1038/s41592-024-02439-8, Methods: BACS for Ψ detection and bioinformatic analysis"
CDNA = role("HeLa RNA-derived first-strand cDNA")
UMI = Segment("6-base UMI", "NNNNNN", "umi", placeholder=True, length_bp=6,
              feature=feature("cdna_umi", "umi", "random"))
ADAPTER = Segment("cDNA adapter arm", TRIM_SEEN_IN_READ1[:22])


def strand(label, parts, *, mod5="", mod3=""):
    sc = Scene()
    sc.strand("strand", list(parts), label=label, mod5=mod5, mod3=mod3)
    return sc


def silane_cleanup(graph, ident, template, label):
    beads = graph.input(ident + "_beads", "Dynabeads MyOne Silane", MaterialKind.CONDITION)
    retained = graph.product(ident + "_eluate", label, MaterialKind.MOLECULAR, state=template.state)
    separated = graph.product(ident + "_remainder", "Physically separated cleanup fraction", MaterialKind.WASTE)
    graph.react(ident, label, StepKind.CLEANUP,
                ((template, InputRole.TEMPLATE), (beads, InputRole.CONDITION)), (retained, separated))
    graph.discard(separated, "Outside the recovered eluate; partition is unquantified.")
    return retained


def protocol_graph():
    graph = ProtocolGraph("BACS human untreated-control library handoff",
                          authority=SOURCE, representation="published_instance")
    cdna = graph.input("cdna", "Untreated HeLa control first-strand cDNA after primer and RNA removal",
                       MaterialKind.MOLECULAR, state=strand("Control first strand", (CDNA,), mod3="OH"),
                       primary=True)
    purified = silane_cleanup(graph, "before_ligation", cdna, "Recover first-strand cDNA eluate")
    adapter = graph.input("cdna_adapter", "5′-phosphorylated, 3′-blocked cDNA adapter", MaterialKind.ADAPTER,
                          state=strand("cDNA adapter", (UMI, ADAPTER), mod5="P", mod3="SpC3"), source=SOURCE)
    ligase = graph.input("ligase", "T4 RNA ligase 1", MaterialKind.CATALYST)
    ready = Scene()
    ready.strand("cdna", [CDNA], label="Control cDNA acceptor", mod3="OH")
    ready.strand("adapter", [UMI, ADAPTER], label=adapter.label, mod5="P", mod3="SpC3")
    ready.ligation_end("cdna", CDNA.name, kind="single-strand", polarity="3-prime", owner="substrate")
    ready.ligation_end("adapter", UMI.name, kind="single-strand", polarity="5-prime", owner="adapter")
    geometry = AdapterLigationGeometry.known(
        "single-strand", ready, statement="Ligate the donor 5′ phosphate to the compatible cDNA 3′ hydroxyl.")
    product_state = strand("UMI adapter on the cDNA 3′ end", (CDNA, UMI, ADAPTER), mod3="SpC3")
    product_state.junction("strand", CDNA.name, UMI.name, text="sealed cDNA–adapter junction")
    joined = graph.product("ligated_cdna", "cDNA with a covalently attached UMI adapter",
                           MaterialKind.MOLECULAR, state=product_state)
    graph.react("attach_cdna_adapter", "Ligate the UMI adapter to the recovered cDNA 3′ end", StepKind.LIGATION,
                ((purified, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST)),
                (joined,), geometry=geometry)
    recovered = silane_cleanup(graph, "after_ligation", joined, "Recover adapter-bearing cDNA for indexing")
    index_stock = graph.input("dual_index_stock", "NEBNext 96 Unique Dual Index Primer Pairs",
                              MaterialKind.MOLECULAR)
    i5 = graph.product("index_i5", "i5 oligo component of the selected primer pair",
                     MaterialKind.OLIGO)
    i7 = graph.product("index_i7", "i7 oligo component of the selected primer pair",
                     MaterialKind.OLIGO)
    graph.react("declare_index_components", "Identify the two oligos supplied by one primer pair",
                StepKind.GENERIC, ((index_stock, InputRole.TEMPLATE),), (i5, i7), changes_molecule=False)
    master_mix = graph.input("q5_master_mix", "NEBNext Ultra II Q5 Master Mix",
                             MaterialKind.CATALYST)
    indexed = graph.product("indexed_cdna", "Dual-indexed control cDNA", MaterialKind.MOLECULAR)
    graph.react("index_pcr", "Amplify with a unique dual-index pair for 10–12 cycles",
                StepKind.PCR,
                ((recovered, InputRole.TEMPLATE), (i5, InputRole.STRUCTURAL),
                 (i7, InputRole.STRUCTURAL), (master_mix, InputRole.CATALYST)),
                (indexed,), geometry=PCRGeometry.unavailable(
                    recovered.state, reason="Actual index-pair assignment and primer footprints remain open."))
    ampure = graph.input("ampure", "0.8× AMPure XP cleanup", MaterialKind.SELECTION)
    cleaned = graph.product("cleaned_indexed_cdna", "Purified control library", MaterialKind.LIBRARY)
    cleanup_waste = graph.product("ampure_waste", "AMPure-separated fraction", MaterialKind.WASTE)
    graph.react("cleanup_indexed_cdna", "Purify the indexed cDNA", StepKind.CLEANUP,
                ((indexed, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)),
                (cleaned, cleanup_waste))
    graph.discard(cleanup_waste, "Outside the purified control library.")
    graph.sequence(cleaned, SequencingPlan(
        acquired_roles=("Read 1", "Read 2"),
        read_lengths={"Read 1": 60, "Read 2": 60},
        limitation="Published NextSeq 2000 paired-end 60 bp run. Index cycles and exact contacts remain open.",
    ))
    graph.declare_reviewed_scope(
        ("cdna", "before_ligation_beads", "before_ligation", "cdna_adapter", "ligase", "attach_cdna_adapter",
         "after_ligation_beads", "after_ligation", "dual_index_stock", "declare_index_components",
         "q5_master_mix", "index_pcr", "ampure", "cleanup_indexed_cdna"),
        SOURCE,
    )
    graph.add_source_item(SourceItem("indexing", "Dual-index PCR and read geometry",
                                     "Study-era NEBNext Multiplex Oligos for Illumina (96 Unique Dual Index Primer Pairs)"))
    return graph


def render_page():
    graph = protocol_graph()
    return "\n".join([
        head("BACS human control"), '<main class="wrap"><h1>BACS human untreated control</h1>',
        '<p><a href="01_pending_review.html">Research notes</a></p>',
        info(SOURCE),
        info("Private preview of adapter attachment, indexing and cleanup for HeLa control cDNA."),
        workflow_panel(workflow_from_protocol_graph(graph, "cleaned_indexed_cdna")),
        "</main>",
    ])


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("Adapter ligation consumes the first Silane eluate",
          graph.steps["attach_cdna_adapter"].inputs[0].material, "before_ligation_eluate")
    check("Post-ligation cleanup consumes the joined cDNA", graph.steps["after_ligation"].inputs[0].material,
          "ligated_cdna")
    check("Index PCR consumes the second Silane eluate",
          graph.steps["index_pcr"].inputs[0].material, "after_ligation_eluate")
    check("Private preview has no publication marker", "data-protocol-complete=" in render_page(), False)
    check.report()
