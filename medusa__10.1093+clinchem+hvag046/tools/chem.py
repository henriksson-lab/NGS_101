"""Private preview of the streamlined MEDUSA human-DNA end preparation."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Scene, Segment, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SourceItem, StepKind, Terminal

PAGE_FILE = "medusa.html"
TITLE = "MEDUSA — end repair, nucleotide depletion and dA-tailing"
SOURCE = "Xiong et al. (2026), doi:10.1093/clinchem/hvag046, Fig. 1A and streamlined MEDUSA Results"


def ends(*, tailed=False):
    insert = Segment("representative genomic span", "N" * 20, placeholder=True, inferred=True)
    opposite = Segment("opposite genomic span", "N" * 20, placeholder=True, inferred=True)
    tail = Segment("3′ dA tail", "A", inferred=True)
    scene = Scene()
    scene.strand("top", [insert, tail] if tailed else [insert])
    scene.anneal("bottom", [opposite, tail] if tailed else [opposite], to="top",
                 pair=(opposite.name, insert.name), unpaired=(tail.name,) if tailed else ())
    if tailed:
        for strand in ("top", "bottom"):
            scene.ligation_end(strand, tail.name, kind="cohesive", polarity="3-prime", owner="substrate")
    return scene


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    source = graph.input("human_gdna", "Sheared human blood-cell genomic DNA",
                         MaterialKind.MOLECULAR, primary=True)
    enzymes = graph.input("repair_mix", "Streamlined repair and nick-sealing enzyme mixture",
                          MaterialKind.CATALYST)
    nucleotides = graph.input("repair_nt", "Nucleotides supplied for end repair", MaterialKind.MOLECULAR)
    repaired = graph.product("repaired", "End-repaired DNA with residual nucleotide and reagent pools",
                             MaterialKind.MOLECULAR, state=ends())
    graph.react("repair", "INFERRED — representative repaired duplex after restricted fill-in and nick sealing",
                StepKind.END_REPAIR, ((source, InputRole.TEMPLATE), (enzymes, InputRole.CATALYST),
                                      (nucleotides, InputRole.STRUCTURAL)), (repaired,))
    apyrase = graph.input("apyrase", "Apyrase", MaterialKind.CATALYST)
    depleted = graph.product("depleted", "DNA preparation after apyrase, with nucleotide hydrolysis products",
                             MaterialKind.MOLECULAR, state=repaired.state)
    graph.react("deplete", "Hydrolyze residual nucleotide carryover before tailing", StepKind.DIGESTION,
                ((repaired, InputRole.TEMPLATE), (apyrase, InputRole.CATALYST)), (depleted,))
    heat = graph.input("apyrase_heat", "Source apyrase heat-inactivation program", MaterialKind.CONDITION)
    inactivated = graph.product("inactivated", "Apyrase-treated preparation after heat inactivation",
                                 MaterialKind.MOLECULAR, state=depleted.state)
    graph.react("inactivate_apyrase", "Heat-inactivate apyrase before supplying dATP",
                StepKind.THERMAL_TREATMENT,
                ((depleted, InputRole.TEMPLATE), (heat, InputRole.CONDITION)), (inactivated,),
                changes_molecule=False)
    tailing = graph.input("tailing_mix", "Klenow exo-minus and Taq polymerase", MaterialKind.CATALYST)
    datp = graph.input("tailing_datp", "Fresh dATP", MaterialKind.MOLECULAR)
    tailed = graph.product("tailed", "Adapter-ready representative duplex and reaction companions",
                           MaterialKind.MOLECULAR, state=ends(tailed=True))
    graph.react("tail", "INFERRED — add opposing 3′ dA tails after nucleotide depletion",
                StepKind.TAILING, ((inactivated, InputRole.TEMPLATE), (tailing, InputRole.CATALYST),
                 (datp, InputRole.STRUCTURAL)), (tailed,))
    graph.declare_reviewed_scope((apyrase.id, "deplete", heat.id, "inactivate_apyrase",
                                  tailing.id, datp.id, "tail"),
                                 SOURCE + ", Methods, MEDUSA protocol steps 2 and 3")
    graph.mark_terminal(Terminal(tailed.id, Disposition.UNRESOLVED, "Input to the subsequent library preparation."))
    graph.add_source_item(SourceItem(
        "supplement", "Exact source supplement and CODEC library component assignment",
        "Preview covers the streamlined end-preparation handoff only. The optional base-excision branch and adapter/PCR geometry remain open.",
    ))
    return graph


def render_page():
    graph = protocol_graph()
    return "".join((head(TITLE), '<main class="wrap"><h1>' + TITLE + '</h1>',
                    info(SOURCE), '<p><a href="01_medusa.html">Research notes</a></p>',
                    info("Private preview of the reported human genomic DNA end-preparation handoff."),
                    workflow_panel(workflow_from_protocol_graph(graph, "tailed")), "</main>"))


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("Apyrase acts on the repaired preparation", graph.steps["deplete"].inputs[0].material, "repaired")
    check("Tailing follows apyrase inactivation", graph.steps["tail"].inputs[0].material, "inactivated")
    check("The source library handoff remains unresolved", graph.terminals["tailed"].disposition,
          Disposition.UNRESOLVED)
    check.report()
