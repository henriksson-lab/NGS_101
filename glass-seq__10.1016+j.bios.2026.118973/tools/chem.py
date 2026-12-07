"""Private GLASS-seq handoff supported by the defining abstract."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from chemdraw import feature, workflow_from_protocol_graph, workflow_panel
from page import head, info
from pcr import PCRGeometry
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SourceItem, StepKind, Terminal
from protocol_model import molecule, role

PAGE_FILE = "glass-seq.html"
SOURCE = "Chen, Teng and Tang, doi:10.1016/j.bios.2026.118973, published abstract, PMID 42379044"


def protocol_graph():
    graph = ProtocolGraph("GLASS-seq mouse-brain reporter indexing", authority=SOURCE,
                          representation="published_instance")
    reporter = graph.input(
        "regional_reporters", "Ligated reporter preparation associated with the dissected mouse-brain region",
        MaterialKind.MOLECULAR,
        state=molecule("Region-associated reporter preparation", (role("ligated split-probe reporters"),)),
        primary=True,
    )
    reagents = graph.input("indexing_reagents", "Reagents for the reported X/Y-indexing PCR",
                           MaterialKind.MOLECULAR)
    forward = graph.product("forward_primer_class", "Forward PCR primer contribution, order open",
                            MaterialKind.OLIGO)
    reverse = graph.product("reverse_primer_class", "Reverse PCR primer contribution, order open",
                            MaterialKind.OLIGO)
    polymerase = graph.product("polymerase_class", "PCR polymerase contribution, identity open",
                               MaterialKind.CATALYST)
    graph.react("indexing_components", "Identify functions within the unresolved PCR inventory",
                StepKind.GENERIC, ((reagents, InputRole.TEMPLATE),),
                (forward, reverse, polymerase), changes_molecule=False,
                reason="Functional inventory. Reagent packaging and exact roles of the X/Y "
                       "index oligos remain unresolved.")
    roi = feature("glass_roi_xy", "spatial_barcode", "unknown",
                  note="X/Y indexes identify the sampled region. Order and placement remain unassembled.")
    indexed = graph.product(
        "indexed_library", "X/Y region-indexed reporter library", MaterialKind.LIBRARY,
        state=molecule("Indexed reporter preparation",
                       (role("X/Y-indexed reporter, layout open", molecular_feature=roi),)),
    )
    graph.react("index_reporters", "Append the region's X/Y indexes by PCR", StepKind.PCR,
                ((reporter, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)), (indexed,),
                geometry=PCRGeometry.unavailable(
                    reporter.state, reason="The published abstract establishes indexing-PCR. "
                    "Ordered primers, reporter recovery and occupied contacts remain open."))
    graph.mark_terminal(Terminal(
        indexed.id, Disposition.UNRESOLVED,
        "Abstract-supported library class; no exact finished library or sequencing geometry is asserted.",
    ))
    graph.declare_reviewed_scope(("regional_reporters", "indexing_reagents", "indexing_components", "index_reporters"), SOURCE)
    graph.add_source_item(SourceItem(
        "full_methods", "Ordered reporter recovery and exact library geometry",
        "Published article Methods, actual chemistry supplements and run documentation",
    ))
    return graph


def render_page():
    graph = protocol_graph()
    return "\n".join([
        head("GLASS-seq"), '<main class="wrap"><h1>GLASS-seq</h1>',
        '<p><a href="01_glass-seq.html">Research notes</a></p>', info(SOURCE),
        info("Private preview of the abstract-supported handoff for a sampled mouse-brain region."),
        workflow_panel(workflow_from_protocol_graph(graph, "indexed_library")), "</main>",
    ])


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("Indexing PCR receives the region's ligated reporters",
          graph.steps["index_reporters"].inputs[0].material, "regional_reporters")
    identifier = graph.materials["indexed_library"].state.strands["molecule"].segs[0].feature
    check("The identifier is a spatial barcode", identifier.role, "spatial_barcode")
    check("Exact sequencer endpoint remains unresolved",
          graph.terminals["indexed_library"].disposition, Disposition.UNRESOLVED)
    check("Private preview has no publication marker", "data-protocol-complete=" in render_page(), False)
    check.report()
