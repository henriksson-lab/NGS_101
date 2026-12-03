"""Private SPIDR preview of the separation of cDNA and antibody-tag precursors."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from chemdraw import workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SourceItem, StepKind, Terminal
from protocol_model import molecule, role

PAGE_FILE = "spidr.html"
SOURCE = "Wolin et al., doi:10.1016/j.cell.2025.06.042, STAR Methods: Library preparation"


def protocol_graph():
    graph = ProtocolGraph("SPIDR", authority=SOURCE, representation="published_instance")
    eluate = graph.input(
        "mixed_eluate", "Eluate from a barcoded bead aliquot", MaterialKind.MOLECULAR,
        state=molecule("Mixed DNA eluate", (role("barcoded cellular cDNA"), role("biotinylated antibody tags"))),
        primary=True,
    )
    beads = graph.input("tag_capture_beads", "MyOne Streptavidin C1 Dynabeads", MaterialKind.SELECTION)
    tags = graph.product("bound_tags", "Magnet-retained antibody tags", MaterialKind.MOLECULAR,
                         state=molecule("On-bead tag preparation", (role("biotinylated antibody tags"),)))
    supernatant = graph.product("cdna_supernatant", "Transferred cDNA-containing supernatant", MaterialKind.MOLECULAR,
                                state=molecule("Transferred liquid", (role("cDNA including empty-insert products"),)))
    graph.react("capture_tags", "Capture biotinylated tags and transfer the cDNA-containing liquid",
                StepKind.AFFINITY_CAPTURE,
                ((eluate, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (supernatant, tags))
    graph.mark_terminal(Terminal(
        tags.id, Disposition.UNRESOLVED, "Separate input for source on-bead antibody-tag PCR.",
    ))

    probe = graph.input("anti_rpm", "Biotinylated antisense probe against the RT primer–splint junction",
                        MaterialKind.OLIGO)
    depletion_beads = graph.input("depletion_beads", "MyOne Streptavidin C1 Dynabeads", MaterialKind.SELECTION)
    retained = graph.product("depleted_cdna", "Second supernatant containing remaining cDNA", MaterialKind.MOLECULAR,
                             state=molecule("cDNA after depletion", (role("barcoded cDNA remaining in solution"),)))
    removed = graph.product("bound_depletion_fraction", "Separated bead-bound probe complexes", MaterialKind.WASTE)
    graph.react("deplete_empty", "Deplete junction-binding products and retain the second supernatant",
                StepKind.AFFINITY_CAPTURE,
                ((supernatant, InputRole.TEMPLATE), (probe, InputRole.STRUCTURAL),
                 (depletion_beads, InputRole.SELECTION)), (retained, removed))
    graph.discard(removed, "Bead fraction leaves the retained cDNA route; exact partition is unquantified.")

    silane = graph.input("silane", "Silane bead cDNA cleanup", MaterialKind.CONDITION)
    purified = graph.product("cdna_pcr_input", "Silane-cleaned cDNA for indexing PCR", MaterialKind.MOLECULAR,
                             state=retained.state)
    separated = graph.product("silane_cleanup_remainder", "Separated cleanup fraction", MaterialKind.WASTE)
    graph.react("clean_cdna", "Clean the recovered cDNA on Silane beads", StepKind.CLEANUP,
                ((retained, InputRole.TEMPLATE), (silane, InputRole.CONDITION)), (purified, separated))
    graph.discard(separated, "Outside the recovered cDNA preparation.")
    graph.mark_terminal(Terminal(
        purified.id, Disposition.UNRESOLVED, "Source input for the distinct cDNA indexing PCR.",
    ))
    graph.declare_reviewed_scope(
        ("mixed_eluate", "tag_capture_beads", "capture_tags", "anti_rpm", "depletion_beads",
         "deplete_empty", "silane", "clean_cdna"),
        SOURCE,
    )
    graph.add_source_item(SourceItem("local_oligos", "Study-specific oligo and indexed PCR layouts",
                                     "SPIDR defining final publication, STAR Methods and associated supplemental tables"))
    graph.add_source_item(SourceItem("splint", "Delegated 3′ cDNA splint ligation",
                                     "Quinodoz et al. (2021), doi:10.1016/j.cell.2021.10.014"))
    graph.add_source_item(SourceItem("silane_details", "Delegated Silane cleanup procedure",
                                     "Shishkin et al. (2015), doi:10.1038/nmeth.3313"))
    return graph


def render_page():
    graph = protocol_graph()
    return "\n".join([
        head("SPIDR"), '<main class="wrap"><h1>SPIDR</h1>',
        '<p><a href="01_identity.html">Research notes</a></p>',
        info(SOURCE),
        info("Private preview of separate library precursors in the endogenous mammalian RNA measurement."),
        workflow_panel(workflow_from_protocol_graph(graph, "cdna_pcr_input")),
        info("The first magnet-retained antibody-tag fraction feeds its own on-bead PCR. "
             "The Silane-cleaned second supernatant is the cDNA indexing-PCR input."),
        "</main>",
    ])


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("The first magnetic separation yields separate cDNA and tag preparations",
          graph.steps["capture_tags"].outputs, ("cdna_supernatant", "bound_tags"))
    check("Probe depletion acts on transferred cDNA supernatant",
          graph.steps["deplete_empty"].inputs[0].material, "cdna_supernatant")
    check("Silane cleanup uses the second supernatant",
          graph.steps["clean_cdna"].inputs[0].material, "depleted_cdna")
    check("Private preview has no publication marker", "data-protocol-complete=" in render_page(), False)
    check.report()
