"""Private MPE-seq preview of the recovered DNA and adapter-ready handoff."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Scene, Segment, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SourceItem, StepKind, Terminal

PAGE_FILE = "mpe-seq.html"
TITLE = "MPE-seq — recovered chromatin DNA to adapter-ready fragments"
SOURCE = "Ishii et al., PNAS 2015, Preparation of Sequencing Libraries; correction 10.1073/pnas.1916397116"


def fragment(*, tailed=False):
    """Selected duplex with unknown insert and, after tailing, opposing 3′ dA overhangs."""
    insert = Segment("genomic insert", "N" * 20, placeholder=True)
    opposite = Segment("opposite genomic strand", "N" * 20, placeholder=True)
    tail = Segment("3′ dA overhang", "A")
    scene = Scene()
    scene.strand("top", [insert, tail] if tailed else [insert], label="Repaired DNA fragment")
    scene.anneal("bottom", [opposite, tail] if tailed else [opposite], to="top",
                 pair=(opposite.name, insert.name), unpaired=(tail.name,) if tailed else (),
                 label="Opposite strand")
    return scene


def cleanup(graph, key, material):
    column = graph.input(key + "_column", "MinElute column", MaterialKind.SELECTION)
    kept = graph.product(key + "_eluate", "Recovered DNA eluate", MaterialKind.MOLECULAR,
                         state=material.state)
    waste = graph.product(key + "_waste", "Removed column fraction", MaterialKind.WASTE)
    graph.react(key, "Recover DNA through MinElute cleanup", StepKind.CLEANUP,
                ((material, InputRole.TEMPLATE), (column, InputRole.SELECTION)), (kept, waste))
    graph.discard(waste, "Removed by column purification. Exact composition unresolved.")
    return kept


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
    end_it = graph.input("end_it", "Epicentre End-It DNA End-Repair Kit", MaterialKind.CATALYST)
    repaired = graph.product("repaired", "End-repaired representative blunt DNA",
                             MaterialKind.MOLECULAR, state=fragment())
    graph.react("end_repair", "Repair the selected DNA fragments", StepKind.END_REPAIR,
                ((sample, InputRole.TEMPLATE), (end_it, InputRole.CATALYST)), (repaired,))
    recovered = cleanup(graph, "post_repair", repaired)
    klenow = graph.input("klenow", "Klenow exo− polymerase", MaterialKind.CATALYST)
    datp = graph.input("datp", "dATP", MaterialKind.MOLECULAR)
    tailed = graph.product("tailed", "Representative dA-tailed duplex fragment",
                           MaterialKind.MOLECULAR, state=fragment(tailed=True))
    graph.react("tail", "Add opposite 3′ dA overhangs", StepKind.TAILING,
                ((recovered, InputRole.TEMPLATE), (klenow, InputRole.CATALYST),
                 (datp, InputRole.STRUCTURAL)), (tailed,))
    adapter_input = cleanup(graph, "post_tail", tailed)
    graph.mark_terminal(Terminal(adapter_input.id, Disposition.UNRESOLVED,
                                 "Recovered DNA is the source-described TruSeq ligation input."))
    graph.add_source_item(SourceItem(
        "remaining_library", "Versioned End-It and TruSeq specifics and downstream library geometry",
        "Exact adapters, qPCR and PCR oligos and acquired read structure remain open.",
    ))
    return graph


def render_page():
    graph = protocol_graph()
    return "".join((head(TITLE), '<main class="wrap"><h1>' + TITLE + '</h1>',
                    info(SOURCE), '<p><a href="01_mpe_seq.html">Research notes</a></p>',
                    info("Private preview of the standard MPE-seq DNA library handoff."),
                    workflow_panel(workflow_from_protocol_graph(graph, "post_tail_eluate")), "</main>"))


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("End repair uses the allocated 100 ng sample", graph.steps["end_repair"].inputs[0].material,
          "library_input")
    check("Tailing receives purified end-repaired DNA", graph.steps["tail"].inputs[0].material,
          "post_repair_eluate")
    check("Purified tailed DNA remains the open adapter input", graph.terminals["post_tail_eluate"].disposition,
          Disposition.UNRESOLVED)
    check.report()
