"""Private RiboLace preview of the purified footprint RNA handoff."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from chemdraw import workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SourceItem, StepKind, Terminal
from protocol_model import molecule, role

PAGE_FILE = "ribolace.html"
SOURCE = "Clamer et al. (2018), doi:10.1016/j.celrep.2018.09.084, STAR Methods: Purification of active polysomes and ribosomes with RiboLace"


def protocol_graph():
    graph = ProtocolGraph("RiboLace", authority=SOURCE, representation="published_instance")
    digest = graph.input(
        "quenched_digest", "Quenched nuclease digest of mammalian lysate", MaterialKind.MOLECULAR,
        state=molecule("Nuclease-treated lysate", (role("ribosome-associated RNA footprints"),)),
        primary=True,
    )
    beads = graph.input("capture_beads", "Functionalized RiboLace beads", MaterialKind.SELECTION)
    captured = graph.product(
        "captured", "Magnet-retained bead-associated ribosomes", MaterialKind.MOLECULAR,
        state=molecule("Magnet-retained complexes", (role("bead-bound ribosomes retaining footprint RNA"),)),
    )
    unbound = graph.product("unbound", "Unbound supernatant", MaterialKind.WASTE)
    graph.react("capture", "Capture ribosome complexes on RiboLace beads and separate the supernatant",
                StepKind.AFFINITY_CAPTURE,
                ((digest, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (captured, unbound))
    graph.discard(unbound, "The original Methods discards the unbound supernatant.")
    wash_buffer = graph.input("wash_buffer", "W-buffer", MaterialKind.CONDITION)
    washed = graph.product("washed_beads", "Washed bead-associated ribosomes", MaterialKind.MOLECULAR,
                           state=captured.state)
    washes = graph.product("wash_fractions", "Separated bead washes", MaterialKind.WASTE)
    graph.react("wash", "Wash the magnet-retained beads twice", StepKind.CLEANUP,
                ((captured, InputRole.TEMPLATE), (wash_buffer, InputRole.CONDITION)), (washed, washes))
    graph.discard(washes, "Separated washes leave the retained preparation.")
    extraction = graph.input("extraction", "SDS and proteinase K treatment followed by acid phenol–chloroform",
                             MaterialKind.CONDITION)
    footprints = graph.product("footprint_rna", "Extracted RNA containing ribosome-protected fragments",
                               MaterialKind.MOLECULAR,
                               state=molecule("Recovered RNA", (role("ribosome-protected RNA fragments"),)))
    remainder = graph.product("extraction_remainder", "Separated extraction remainder", MaterialKind.WASTE)
    graph.react("extract", "Release and recover footprint RNA from the washed complexes", StepKind.EXTRACTION,
                ((washed, InputRole.TEMPLATE), (extraction, InputRole.CONDITION)), (footprints, remainder))
    graph.discard(remainder, "Outside the recovered RNA preparation.")
    amplified = graph.product("amplified_library", "Source amplified footprint library",
                              MaterialKind.MOLECULAR)
    graph.react("library_preparation", "Apply the adapted footprint library procedure",
                StepKind.MAGIC, ((footprints, InputRole.TEMPLATE),), (amplified,),
                reason="The article cites Ingolia 2012 and prints local final size selection. "
                       "The exact local adaptations and Table S2 primers remain open.")
    gel = graph.input("native_page", "8% native TBE polyacrylamide", MaterialKind.SELECTION)
    selected = graph.product("selected_library", "Recovered approximately 175 nt library class",
                             MaterialKind.LIBRARY)
    excluded = graph.product("gel_remainder", "Other gel fractions", MaterialKind.WASTE)
    graph.react("select_library", "Recover the reported library band", StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (gel, InputRole.SELECTION)), (selected, excluded))
    graph.discard(excluded, "Only the selected band was recovered for downstream work.")
    assay = graph.product("bioanalyzer_aliquot", "Agilent High Sensitivity DNA aliquot", MaterialKind.QC)
    library = graph.product("retained_library", "Library stock after the Bioanalyzer allocation",
                            MaterialKind.LIBRARY)
    graph.react("allocate_qc", "Allocate a separate Bioanalyzer aliquot", StepKind.SPLIT,
                ((selected, InputRole.TEMPLATE),), (assay, library))
    graph.mark_terminal(Terminal(assay.id, Disposition.QC, "Source library characterization."))
    graph.mark_terminal(Terminal(library.id, Disposition.UNRESOLVED,
                                 "Reported Ribo-seq continuation; exact library and read geometry remain open."))
    graph.declare_reviewed_scope(
        ("quenched_digest", "capture_beads", "capture", "wash_buffer", "wash", "extraction", "extract"),
        SOURCE,
    )
    graph.add_source_item(SourceItem("ingolia", "Adapted footprint library preparation and readout",
                                     "Ingolia et al. 2012, doi:10.1038/nprot.2012.086"))
    graph.add_source_item(SourceItem("table_s2", "Study-specific forward and indexed reverse PCR primers",
                                     "Clamer et al. Supporting Table S2"))
    return graph


def render_page():
    graph = protocol_graph()
    return "\n".join([
        head("RiboLace"), '<main class="wrap"><h1>RiboLace</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        info(SOURCE),
        info("Private preview of the mammalian footprint recovery path."),
        workflow_panel(workflow_from_protocol_graph(graph, "retained_library")),
        info("The defining study reports selection of the amplified library at 175 nt. "
             "The delegated library protocol and study primer table remain open."),
        "</main>",
    ])


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("Unbound capture fraction is physically discarded", graph.terminals["unbound"].disposition,
          Disposition.DISCARD)
    check("Footprint extraction takes the washed retained beads", graph.steps["extract"].inputs[0].material,
          "washed_beads")
    check("Library preparation uses recovered footprint RNA",
          graph.steps["library_preparation"].inputs[0].material, "footprint_rna")
    check("Private preview has no publication marker", "data-protocol-complete=" in render_page(), False)
    check.report()
