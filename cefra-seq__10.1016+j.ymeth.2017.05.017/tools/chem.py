"""Private cytosolic preparation from the ENCODE CeFra-seq document."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import MolecularState, Workflow, workflow_from_protocol_graph, workflow_panel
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
RECOVERY_GUIDE = "https://tools.thermofisher.com/content/sfs/manuals/trizol_ls_reagent.pdf"
RECOVERY_SOURCE = ("ENCODE preparation step 29 and the same catalog number in Invitrogen "
                   "TRIzol LS guide MAN0000806 Rev. A.0, pp. 1–2. The ENCODE document "
                   "does not identify the revision used.")
CYTOSOL_DATA = "https://www.encodeproject.org/experiments/ENCSR384ZXD/"
READ1_FILE = "https://www.encodeproject.org/files/ENCFF966SGR/"
ARCHIVE = "https://www.ncbi.nlm.nih.gov/sra/SRR4421722"


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    homogenate = graph.input("homogenate", "Dounce-homogenized K562 preparation", MaterialKind.BIOLOGICAL,
                             primary=True, source=SOURCE)
    clarification = graph.input("clarification", "Two successive cold clarification spins",
                                MaterialKind.CONDITION, source=SOURCE)
    homogenate_view = molecule("Clarified K562 homogenate", (role("RNA in mixed cellular material"),))
    for count in (1, 2):
        retained = graph.product(f"cleared_{count}", f"Supernatant after clarification {count}",
                                 MaterialKind.MOLECULAR, state=homogenate_view)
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
    cytosol_view = molecule("Retained cytosolic fraction", (role("RNA in cytosolic supernatant"),))
    cytosol = graph.product("cytosol", "Recovered cytosolic supernatant", MaterialKind.MOLECULAR,
                            state=cytosol_view)
    insoluble = graph.product("pellet_for_further_fractionation", "Pellet reserved for membrane and insoluble fractions",
                              MaterialKind.MOLECULAR)
    graph.react("fractionate", "Separate the cytosolic supernatant and retain the other pellet",
                StepKind.CLEANUP, ((homogenate, InputRole.TEMPLATE), (centrifuge, InputRole.CONDITION)),
                (cytosol, insoluble), changes_molecule=False, source=SOURCE)
    graph.mark_terminal(Terminal(insoluble.id, Disposition.UNRESOLVED,
                                 "Feeds a distinct documented fractionation outside this graph."))

    aliquot = graph.product("selected_aliquot", "One 250 µL cytosolic supernatant aliquot", MaterialKind.MOLECULAR,
                            state=cytosol_view)
    peers = graph.product("other_aliquots", "Other independently handled cytosolic aliquots",
                          MaterialKind.MOLECULAR)
    graph.react("allocate", "Dispense independent cytosolic aliquots", StepKind.SPLIT,
                ((cytosol, InputRole.TEMPLATE),), (aliquot, peers), changes_molecule=False, source=SOURCE)
    graph.mark_terminal(Terminal(peers.id, Disposition.UNRESOLVED, "Independent aliquots outside the selected route."))
    trizol = graph.input("trizol_ls", "750 µL TRIzol LS for the 250 µL liquid fraction aliquot",
                         MaterialKind.CONDITION, source=SOURCE)
    stored = graph.product("stored_extract", "Cytosolic aliquot mixed with TRIzol LS and held at −80 °C",
                           MaterialKind.MOLECULAR, state=cytosol_view)
    graph.react("prepare_extract", "Mix with TRIzol LS, hold 10 minutes at room temperature and freeze at −80 °C",
                StepKind.GENERIC, ((aliquot, InputRole.TEMPLATE), (trizol, InputRole.CONDITION)), (stored,),
                changes_molecule=False, source=SOURCE)
    recovery = graph.input("manufacturer_recovery", "Delegated TRIzol LS RNA phase recovery",
                           MaterialKind.CONDITION, source=RECOVERY_SOURCE)
    aqueous = graph.product("cytosolic_aqueous", "RNA-bearing aqueous phase",
                            MaterialKind.MOLECULAR,
                            state=molecule("Aqueous phase", (role("Cytosolic RNA in solution"),)))
    other = graph.product("other_extract_components", "Interphase and lower organic phase",
                          MaterialKind.MOLECULAR)
    graph.react("recover_aqueous", "Cytosolic RNA partitions into the aqueous phase",
                StepKind.EXTRACTION, ((stored, InputRole.TEMPLATE), (recovery, InputRole.CONDITION)),
                (aqueous, other), changes_molecule=False, source=RECOVERY_SOURCE)
    graph.mark_terminal(Terminal(other.id, Disposition.UNRESOLVED,
                                 "Other material includes the separately analyzed protein fraction."))
    precipitation = graph.input("rna_precipitation", "RNA precipitation and pellet recovery",
                                MaterialKind.CONDITION, source=RECOVERY_SOURCE)
    pellet = graph.product("cytosolic_rna_pellet", "Cytosolic RNA pellet", MaterialKind.MOLECULAR,
                           state=molecule("RNA pellet", (role("Precipitated cytosolic RNA"),)))
    decant = graph.product("rna_precipitation_supernatant", "Liquid remaining above the RNA pellet",
                           MaterialKind.WASTE)
    graph.react("precipitate_rna", "RNA is recovered in the precipitated fraction", StepKind.CLEANUP,
                ((aqueous, InputRole.TEMPLATE), (precipitation, InputRole.CONDITION)),
                (pellet, decant), changes_molecule=False, source=RECOVERY_SOURCE)
    graph.discard(decant, "The guide retains the RNA pellet.")
    recovery_workup = graph.input("rna_recovery_workup", "RNA-pellet wash and solubilization",
                                  MaterialKind.CONDITION, source=RECOVERY_SOURCE)
    rna = graph.product("cytosolic_rna", "Extracted cytosolic RNA stock", MaterialKind.MOLECULAR,
                        state=molecule("Selected cytosolic preparation", (role("Mixed cytosolic RNA"),)))
    graph.react("extract_rna", "The recovered cytosolic RNA is resuspended",
                StepKind.EXTRACTION, ((pellet, InputRole.TEMPLATE), (recovery_workup, InputRole.CONDITION)),
                (rna,), changes_molecule=False, source=RECOVERY_SOURCE)
    graph.mark_terminal(Terminal(rna.id, Disposition.UNRESOLVED,
                                 "Recovered RNA before the specific library route has been assigned."))
    graph.declare_reviewed_scope((
        "homogenate", clarification.id, "clarify_1", "clarify_2", centrifuge.id, "fractionate",
        "allocate", trizol.id, "prepare_extract",
    ), SOURCE)
    graph.declare_reviewed_scope((
        recovery.id, "recover_aqueous", precipitation.id, "precipitate_rna",
        recovery_workup.id, "extract_rna",
    ), RECOVERY_SOURCE)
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
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    start = graph.materials["cleared_2"]
    route = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    route.react('Retain the cytosolic supernatant', graph.materials['cytosol'].state.rows(),
                name='Recovered cytosolic supernatant',
                note='The cytosolic RNA is carried in the supernatant. The pellet supplies separate fractions.')
    route.react('Retain the RNA-bearing aqueous phase',
                graph.materials['cytosolic_aqueous'].state.rows(), name='Separated aqueous phase')
    route.react('Recover the cytosolic RNA in a pellet',
                graph.materials['cytosolic_rna_pellet'].state.rows(), name='Cytosolic RNA pellet')
    route.react('Resuspend the recovered cytosolic RNA',
                graph.materials['cytosolic_rna'].state.rows(), name='Extracted cytosolic RNA',
                note='The retained product is a mixed cytosolic RNA stock. The preparation document '
                     'describes poly(A) selection and ribosomal depletion as separate downstream routes.')
    return "".join((
        head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>',
        '<p>The ENCODE preparation separates cytosolic RNA for comparison with other cellular fractions.</p>',
        '<p><a href="01_cefra_seq.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout in the separate ENCODE comparison</h2>',
        read_spec_table((
            read_spec('Read 1', 'Unassigned', 'First transcript-fragment mate in the reverse-stranded library', 'include'),
            read_spec('Read 2', 'Unassigned', 'Opposite transcript-fragment mate in the same library', 'include'),
        ), 'Each mate has a fixed stored length of 50 bases in SRR4421722, '
           'the K562 cytosol poly(A)+ comparison on HiSeq 2000.'),
        f'<p>The lengths are scoped to the <a href="{READ1_FILE}">replicate 2 FASTQ pair</a> '
        f'in <a href="{CYTOSOL_DATA}">ENCSR384ZXD</a>. The 2017 library construction, index '
        'acquisition and exact handoff from the extracted RNA shown below remain open.</p>',
        '<h2>From the clarified homogenate to recovered cytosolic RNA</h2>',
        '<p>The ENCODE document delegates recovery to the TRIzol LS instructions. '
        f'The drawing uses the RNA phase and pellet from <a href="{RECOVERY_GUIDE}">guide Rev. A.0</a>. '
        'The exact revision used by the lab remains open.</p>',
        workflow_panel(route),
        '<details><summary>ENCODE fractionation and RNA extraction</summary>',
        info(f'<a href="{DOCUMENT}">ENCODE sample-preparation document</a>'),
        workflow_panel(workflow_from_protocol_graph(graph, "cytosolic_rna")), '</details>',
        '<details><summary>Scope of the ENCODE sequencing comparison</summary>',
        f'<p><a href="{ARCHIVE}">SRR4421722</a> stores the two fixed 50-base mates.</p>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW), '</details>', "</main>",
    ))


def selftest():
    from checks import Check

    graph = protocol_graph()
    checks = Check()
    checks("The cytosolic fraction receives the second clarified supernatant",
           graph.steps["fractionate"].inputs[0].material, "cleared_2")
    checks("The selected cytosolic TRIzol preparation supplies the parent aqueous fraction",
           graph.steps["recover_aqueous"].inputs[0].material, "stored_extract")
    checks("Recovered RNA traces through the aqueous fraction to the pellet",
           (graph.steps["precipitate_rna"].inputs[0].material, graph.steps["extract_rna"].inputs[0].material),
           ("cytosolic_aqueous", "cytosolic_rna_pellet"))
    checks("The aliquot preserves the selected cytosolic material",
           graph.materials["stored_extract"].state, graph.materials["cytosol"].state)
    checks.report()
