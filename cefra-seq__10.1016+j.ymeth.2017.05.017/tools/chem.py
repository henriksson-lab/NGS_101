"""Private cytosolic preparation from the ENCODE CeFra-seq document."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import (
    AnnotationSlot, Disposition, Highlight, InputRole, MaterialKind, ProtocolGraph, SourceItem, StepKind, Terminal,
)
from protocol_model import molecule, role
from protocol_views import render_annotations

PAGE_FILE = "cefra-seq.html"
TITLE = "CeFra-seq — ENCODE K562 cytosolic preparation"
SOURCE = "Lécuyer lab ENCODE3 preparation document, 1 December 2018, pp. 5–7, steps 7–10, 18–21 and 29."
DOCUMENT = "https://www.encodeproject.org/documents/542c53d0-819d-4197-a2c4-07dd68e3e542/"
CYTOSOL_DATA = "https://www.encodeproject.org/experiments/ENCSR384ZXD/"


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    homogenate = graph.input("homogenate", "Dounce-homogenized K562 preparation", MaterialKind.BIOLOGICAL,
                             primary=True, source=SOURCE)
    clarification = graph.input("clarification", "Two successive cold clarification spins",
                                MaterialKind.CONDITION, source=SOURCE)
    for count in (1, 2):
        retained = graph.product(f"cleared_{count}", f"Supernatant after clarification {count}",
                                 MaterialKind.MOLECULAR)
        pellet = graph.product(f"clarification_pellet_{count}", "Nuclei, debris and retained liquid",
                               MaterialKind.MOLECULAR)
        graph.react(f"clarify_{count}", f"Clarify the preparation and transfer the supernatant, round {count}",
                    StepKind.CLEANUP, ((homogenate, InputRole.TEMPLATE), (clarification, InputRole.CONDITION)),
                    (retained, pellet), changes_molecule=False, source=SOURCE)
        graph.mark_terminal(Terminal(pellet.id, Disposition.UNRESOLVED,
                                     "Separate pellet outside the selected cytosolic route."))
        homogenate = retained

    centrifuge = graph.input("ultracentrifuge", "Clarified S-100 stock at 100,000g for 1 hour at 4 °C",
                             MaterialKind.CONDITION, source=SOURCE)
    cytosol = graph.product("cytosol", "Recovered cytosolic supernatant", MaterialKind.MOLECULAR)
    insoluble = graph.product("pellet_for_further_fractionation", "Pellet reserved for membrane and insoluble fractions",
                              MaterialKind.MOLECULAR)
    graph.react("fractionate", "Separate the cytosolic supernatant and retain the other pellet",
                StepKind.CLEANUP, ((homogenate, InputRole.TEMPLATE), (centrifuge, InputRole.CONDITION)),
                (cytosol, insoluble), changes_molecule=False, source=SOURCE)
    graph.mark_terminal(Terminal(insoluble.id, Disposition.UNRESOLVED,
                                 "Feeds a distinct documented fractionation outside this graph."))

    aliquot = graph.product("selected_aliquot", "One 250 µL cytosolic supernatant aliquot", MaterialKind.MOLECULAR)
    peers = graph.product("other_aliquots", "Other independently handled cytosolic aliquots",
                          MaterialKind.MOLECULAR)
    graph.react("allocate", "Dispense independent cytosolic aliquots", StepKind.SPLIT,
                ((cytosol, InputRole.TEMPLATE),), (aliquot, peers), changes_molecule=False, source=SOURCE)
    graph.mark_terminal(Terminal(peers.id, Disposition.UNRESOLVED, "Independent aliquots outside the selected route."))
    trizol = graph.input("trizol_ls", "750 µL TRIzol LS for the 250 µL liquid fraction aliquot",
                         MaterialKind.CONDITION, source=SOURCE)
    stored = graph.product("stored_extract", "Cytosolic aliquot mixed with TRIzol LS and held at −80 °C",
                           MaterialKind.MOLECULAR)
    graph.react("prepare_extract", "Mix with TRIzol LS, hold 10 minutes at room temperature and freeze at −80 °C",
                StepKind.GENERIC, ((aliquot, InputRole.TEMPLATE), (trizol, InputRole.CONDITION)), (stored,),
                changes_molecule=False, source=SOURCE)
    rna = graph.product("cytosolic_rna", "Extracted cytosolic RNA stock", MaterialKind.MOLECULAR,
                        state=molecule("Selected cytosolic preparation", (role("Mixed cytosolic RNA"),)))
    other = graph.product("other_extract_components", "Protein and remaining extraction material",
                          MaterialKind.MOLECULAR)
    recovery = graph.input("manufacturer_recovery", "Delegated TRIzol LS RNA extraction conditions",
                           MaterialKind.CONDITION, source=SOURCE)
    graph.react("extract_rna", "Recover RNA from the selected cytosolic TRIzol LS preparation",
                StepKind.EXTRACTION, ((stored, InputRole.TEMPLATE), (recovery, InputRole.CONDITION)), (rna, other),
                changes_molecule=False, source=SOURCE)
    graph.mark_terminal(Terminal(other.id, Disposition.UNRESOLVED,
                                 "Other material includes the separately analyzed protein fraction."))
    graph.mark_terminal(Terminal(rna.id, Disposition.UNRESOLVED,
                                 "Recovered RNA before the specific library route has been assigned."))
    graph.declare_reviewed_scope((
        "homogenate", clarification.id, "clarify_1", "clarify_2", centrifuge.id, "fractionate",
        "allocate", trizol.id, "prepare_extract", recovery.id, "extract_rna",
    ), SOURCE)
    graph.add_source_item(SourceItem(
        "defining_library", "Defining 2017 library construction and published sample assignment",
        "The 2018 ENCODE supplement describes the cytosolic physical preparation and two possible "
        "library routes. ENCODE ENCSR384ZXD assigns a poly(A)+ TruSeq cytosolic K562 comparison. "
        "The original 2017 Methods could not be verified beyond its abstract and metadata. "
        "Exact applicability to this worked extraction and adapter/read geometry remain open.",
    ))
    graph.annotate(Highlight(
        "cytosolic_rna", "Scope of ENCODE library metadata",
        "ENCODE ENCSR384ZXD assigns TruSeq chemical fragmentation, SPRI bead selection and "
        "reverse strand specificity to a separate K562 cytosolic poly(A)+ dataset. "
        "The exact 2017 recipe and the match from the illustrated extraction to this dataset remain open.",
    ))
    return graph


def render_page():
    graph = protocol_graph()
    return "".join((
        head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>',
        info(f'<a href="{DOCUMENT}">ENCODE sample-preparation document</a>. Private partial workflow from Dounce homogenate to recovered RNA.'),
        '<p><a href="01_cefra_seq.html">Research notes</a></p>',
        '<h2>Sequencing readout in the separate ENCODE comparison</h2>',
        info(f'<a href="{CYTOSOL_DATA}">ENCSR384ZXD</a> records reverse-stranded poly(A)+ '
             'RNA-seq from K562 cytosol. The released HiSeq 2000 FASTQ file records '
             'list two 50-base mates per pair. This documents the archive readout. '
             'The molecular workflow ends at extracted RNA and the defining 2017 '
             'library-preparation handoff remains unresolved.'),
        workflow_panel(workflow_from_protocol_graph(graph, "cytosolic_rna")),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW), "</main>",
    ))


def selftest():
    from checks import Check

    graph = protocol_graph()
    checks = Check()
    checks("The cytosolic fraction receives the second clarified supernatant",
           graph.steps["fractionate"].inputs[0].material, "cleared_2")
    checks("The selected cytosolic TRIzol preparation supplies extraction",
           graph.steps["extract_rna"].inputs[0].material, "stored_extract")
    checks.report()
