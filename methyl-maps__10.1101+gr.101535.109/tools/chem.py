"""Private Methyl-MAPS preview of human DNA mate-pair recovery before PCR."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from chemdraw import workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SourceItem, StepKind, Terminal
from protocol_model import molecule, role

PAGE_FILE = "methyl-maps.html"
SOURCE = "Edwards et al., doi:10.1101/gr.101535.109, Methods: Paired-end library preparation"


def protocol_graph():
    graph = ProtocolGraph("Methyl-MAPS mate-pair capture", authority=SOURCE,
                          representation="published_instance")
    preparation = graph.input(
        "linked_tags", "Human RE-compartment mate-pair preparation after EcoP15I digestion and P1/P2 linker ligation",
        MaterialKind.MOLECULAR,
        state=molecule("Mate-pair ligation mixture", (role("mate tags with biotinylated internal adaptor"),)),
        primary=True,
    )
    beads = graph.input("m280", "Streptavidin M280 beads", MaterialKind.SELECTION)
    retained = graph.product("retained", "Bead-bound mate-pair DNA", MaterialKind.MOLECULAR,
                             state=molecule("Streptavidin bead fraction", (role("internal-adaptor-bound mate tags"),)))
    other = graph.product("unbound", "Unbound capture fraction", MaterialKind.MOLECULAR)
    graph.react("capture", "Capture DNA through biotin on the internal adaptor", StepKind.AFFINITY_CAPTURE,
                ((preparation, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (retained, other))
    graph.mark_terminal(Terminal(other.id, Disposition.UNRESOLVED,
                                 "Outside the retained bead route; molecular recovery is unquantified."))

    wash = graph.input("wash_buffer", "Sequential washes of bound beads", MaterialKind.CONDITION)
    washed = graph.product("washed_beads", "Washed mate-pair DNA on beads", MaterialKind.MOLECULAR,
                           state=retained.state)
    separated = graph.product("wash_remainder", "Physically separated wash fractions", MaterialKind.WASTE)
    graph.react("wash", "Wash the captured mate-pair preparation", StepKind.CLEANUP,
                ((retained, InputRole.TEMPLATE), (wash, InputRole.CONDITION)), (washed, separated))
    graph.discard(separated, "Removed from the retained bead preparation.")

    polymerase = graph.input("pol_i", "DNA polymerase I", MaterialKind.CATALYST)
    dntps = graph.input("dntps", "Deoxynucleotides", MaterialKind.MOLECULAR)
    bound_template = graph.product(
        "bead_pcr_input", "Polymerase-treated on-bead template for the L-PCR primers", MaterialKind.MOLECULAR,
        state=molecule("Bead template", (role("polymerase-treated mate-pair DNA retained on beads"),)),
    )
    graph.react("pol_i_treatment", "Treat the washed bead-bound DNA with DNA polymerase I", StepKind.EXTENSION,
                ((washed, InputRole.TEMPLATE), (polymerase, InputRole.CATALYST), (dntps, InputRole.STRUCTURAL)),
                (bound_template,))
    graph.mark_terminal(Terminal(
        bound_template.id, Disposition.UNRESOLVED,
        "Input for the study's test and production PCRs. Exact local linker and primer geometry remain open.",
    ))
    graph.declare_reviewed_scope(
        ("linked_tags", "m280", "capture", "wash_buffer", "wash", "pol_i", "dntps", "pol_i_treatment"),
        SOURCE,
    )
    graph.add_source_item(SourceItem("solid_protocol", "Exact source mate-pair adaptors and primer geometry",
                                     "Applied Biosystems SOLiD System Mate-paired Library Preparation Protocol"))
    return graph


def render_page():
    graph = protocol_graph()
    return "\n".join([
        head("Methyl-MAPS"), '<main class="wrap"><h1>Methyl-MAPS</h1>',
        '<p><a href="01_source_access.html">Research notes</a></p>', info(SOURCE),
        info("Private preview of the human restriction-enzyme compartment after mate-pair linker ligation."),
        workflow_panel(workflow_from_protocol_graph(graph, "bead_pcr_input")),
        info("The original places test and production PCR after on-bead processing. "
             "The selected amplified library band was recovered before SOLiD acquisition."),
        "</main>",
    ])


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("The bound fraction supplies the bead washes", graph.steps["wash"].inputs[0].material, "retained")
    check("Polymerase treatment uses washed bead-associated DNA",
          graph.steps["pol_i_treatment"].inputs[0].material, "washed_beads")
    check("The on-bead PCR precursor stays unresolved",
          graph.terminals["bead_pcr_input"].disposition, Disposition.UNRESOLVED)
    check("Private preview has no publication marker", "data-protocol-complete=" in render_page(), False)
    check.report()
