"""Private preview of the streamlined MEDUSA human-DNA end preparation."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Scene, Segment, MolecularState, Workflow, panel, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SourceItem, StepKind, Terminal
from protocol_model import role
import seqprimers as sp

PAGE_FILE = "medusa.html"
TITLE = "MEDUSA — end repair, nucleotide depletion and dA-tailing"
SOURCE = "Xiong et al. (2026), doi:10.1093/clinchem/hvag046, Figs. 1A and 3A, streamlined MEDUSA Results"
CODEC_REFERENCE = "https://doi.org/10.1038/s41588-023-01376-0"


def ends(*, tailed=False, free_nucleotides=""):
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
    if free_nucleotides:
        scene.strand("separate nucleotide pool", [role(free_nucleotides)],
                     label="Independent soluble reaction products")
    return scene


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    sheared = Scene()
    sheared.strand("selected sheared DNA", [role("Genomic DNA with heterogeneous sheared ends")])
    source = graph.input("human_gdna", "Sheared human blood-cell genomic DNA",
                         MaterialKind.MOLECULAR, state=sheared, primary=True)
    enzymes = graph.input("repair_mix", "Streamlined repair and nick-sealing enzyme mixture",
                          MaterialKind.CATALYST)
    nucleotides = graph.input("repair_nt", "Nucleotides supplied for end repair", MaterialKind.MOLECULAR)
    repaired = graph.product("repaired", "End-repaired DNA with residual nucleotide and reagent pools",
                             MaterialKind.MOLECULAR,
                             state=ends(free_nucleotides="Residual free dBTP after fill-in"))
    graph.react("repair", "INFERRED — representative repaired duplex after restricted fill-in and nick sealing",
                StepKind.END_REPAIR, ((source, InputRole.TEMPLATE), (enzymes, InputRole.CATALYST),
                                      (nucleotides, InputRole.STRUCTURAL)), (repaired,))
    apyrase = graph.input("apyrase", "Apyrase", MaterialKind.CATALYST)
    depleted = graph.product("depleted", "DNA preparation after apyrase, with nucleotide hydrolysis products",
                             MaterialKind.MOLECULAR,
                             state=ends(free_nucleotides="Nucleotide hydrolysis products"))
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
    graph.declare_reviewed_scope((source.id, enzymes.id, nucleotides.id, "repair",
                                  apyrase.id, "deplete", heat.id, "inactivate_apyrase",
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
    start = graph.materials["human_gdna"].state
    route = Workflow(MolecularState("Sheared human blood-cell genomic DNA", tuple(start.rows())),
                     track_graph=False)
    for key, title, caption in (
        ("repaired", "INFERRED — limited fill-in and nick sealing repair the fragment",
         "Residual free dBTP remains available in the reaction mixture."),
        ("depleted", "Apyrase hydrolyzes free dBTP before tailing",
         "Nucleotide hydrolysis changes the soluble pool. The original duplex remains the retained substrate."),
        ("tailed", "INFERRED — fresh dATP supplies the opposing 3′ dA tails",
         "Apyrase is inactivated before tailing. The resulting duplex enters the reported CODEC library preparation."),
    ):
        route.react(title, graph.materials[key].state.rows(), name=title, note=caption)
    reference = Scene()
    reference.strand("reference CODEC strand", (
        role("Reference sequencing arm"),
        role("Information from the original Watson strand"),
        role("CODEC linker"),
        role("Reverse-complemented information from the original Crick strand"),
        role("Opposite reference sequencing arm"),
    ))
    return "\n".join((
        head(TITLE), '<main class="wrap"><h1>' + TITLE + '</h1>',
        '<p><a href="01_medusa.html">Research notes</a></p>', info(SOURCE),
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table((
            sp.read_spec("Read 1", "Unassigned", "One end of the concatenated duplex record.", "include"),
            sp.read_spec("Read 2", "Unassigned", "Opposite end. The pair supports comparison of the two original strand sequences.", "include"),
        ), "Figure 3A reports CODEC whole-genome sequencing of the treated blood-cell DNA. "
           "The paired read roles follow the cited CODEC method. Actual cycle and index settings remain open."),
        info(f'<a href="{CODEC_REFERENCE}">Cited CODEC chemistry, Figure 1</a>.'),
        info("The study names dbGaP for sequencing data access. Per-library archive read settings remain open."),
        '<h2>From the sheared duplex to the adapter-ready DNA</h2>', workflow_panel(route),
        '<details><summary>Independent CODEC product reference and source scope</summary>',
        panel(reference.rows(), caption="Cited CODEC topology with unassigned sequence in the MEDUSA library"),
        info("The MEDUSA supplement remains necessary to assign its native adapter, library PCR and run preparation."),
        '</details>',
        '<details><summary>Full selected MEDUSA end preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "tailed")), '</details></main>',
    ))


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("Apyrase acts on the repaired preparation", graph.steps["deplete"].inputs[0].material, "repaired")
    check("Tailing follows apyrase inactivation", graph.steps["tail"].inputs[0].material, "inactivated")
    check("The source library handoff remains unresolved", graph.terminals["tailed"].disposition,
          Disposition.UNRESOLVED)
    check.report()
