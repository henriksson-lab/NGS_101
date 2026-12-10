"""Private GLASS-seq handoff supported by the defining abstract."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from chemdraw import MolecularState, Workflow, feature, workflow_from_protocol_graph, workflow_panel
from page import head, info
from pcr import PCRGeometry
from seqprimers import read_spec, read_spec_table
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SourceItem, StepKind, Terminal
from protocol_model import molecule, role

PAGE_FILE = "glass-seq.html"
SOURCE = "Chen, Teng and Tang, doi:10.1016/j.bios.2026.118973, published abstract, PMID 42379044"


def protocol_graph():
    graph = ProtocolGraph("GLASS-seq mouse-brain reporter indexing", authority=SOURCE,
                          representation="published_instance")
    paired = graph.input(
        "recognized_rna", "Split probes bound to a selected mouse-brain RNA target",
        MaterialKind.MOLECULAR, primary=True,
        state=molecule("Selected split-probe recognition complex",
                       (role("RNA target and two bound probe arms; order and register unassigned"),)),
    )
    reporter_interval = role("Ligated split-probe reporter")
    sealed = graph.product("ligated_reporters", "Selected covalently joined probe products",
                           MaterialKind.MOLECULAR,
                           state=molecule("Joined DNA reporter", (reporter_interval,)))
    ligase = graph.input("splintr", "SplintR ligase", MaterialKind.CATALYST)
    graph.react("ligate_reporters", "Join the two reporters on the recognized RNA",
                StepKind.NICK_SEALING, ((paired, InputRole.TEMPLATE), (ligase, InputRole.CATALYST)),
                (sealed,), source=SOURCE)
    anchor = graph.input("gel_anchor", "Acrylamide-tagged anchoring contribution",
                         MaterialKind.MOLECULAR)
    held = graph.product("gel_reporters", "Probe reporters reversibly retained in the gel",
                         MaterialKind.MOLECULAR,
                         state=molecule("Gel-associated reporter", (reporter_interval,)))
    graph.react("hold_reporters", "Retain the ligated reporters in the gel during imaging",
                StepKind.BINDING, ((sealed, InputRole.TEMPLATE), (anchor, InputRole.STRUCTURAL)),
                (held,), source=SOURCE)
    reporter = graph.product(
        "regional_reporters", "Ligated reporter preparation associated with the dissected mouse-brain region",
        MaterialKind.MOLECULAR,
        state=molecule("Region-associated reporter preparation", (reporter_interval,)),
    )
    region = graph.input("roi_selection", "Selected imaged region", MaterialKind.SELECTION)
    other_regions = graph.product("other_regions", "Remaining gel regions and any retained reporters",
                                  MaterialKind.MOLECULAR)
    graph.react("select_region", "Carry the selected region's reporters to indexing",
                StepKind.SELECTION, ((held, InputRole.TEMPLATE), (region, InputRole.SELECTION)),
                (reporter, other_regions), changes_molecule=False, source=SOURCE,
                reason="The abstract establishes microdissection and regional indexing. "
                       "The intervening molecular recovery and its efficiency remain open.")
    graph.mark_terminal(Terminal(other_regions.id, Disposition.UNRESOLVED,
                                 "Independent regions remain outside the selected library."))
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
    graph.declare_reviewed_scope(
        ("recognized_rna", "splintr", "ligate_reporters", "gel_anchor", "hold_reporters",
         "roi_selection", "select_region", "indexing_reagents", "indexing_components", "index_reporters"),
        SOURCE)
    graph.add_source_item(SourceItem(
        "full_methods", "Ordered reporter recovery and exact library geometry",
        "Published article Methods, actual chemistry supplements and run documentation",
    ))
    return graph


def render_page():
    graph = protocol_graph()
    start = graph.materials["recognized_rna"]
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, action, caption in (
        ("ligated_reporters", "Join the target-bound probes",
         "The selected reporter records a paired recognition event on the RNA. "
         "Probe bases and their occupied register remain open."),
        ("regional_reporters", "Select the region carrying the anchored reporters",
         "Reversible gel anchoring holds the reporter during imaging. Microdissection selects the region "
         "that supplies reporters for its indexed library."),
        ("indexed_library", "Index reporters recovered from the selected region",
         "PCR appends the two spatial identifiers. Reporter recovery, the exact index placement "
         "and primer contacts remain open."),
    ):
        state = graph.materials[key].state
        retained.react(action, state.rows(), name=action, note=caption)

    return "\n".join([
        head("GLASS-seq"), '<main class="wrap"><h1>GLASS-seq</h1>',
        '<p><a href="01_glass-seq.html">Research notes</a></p>',
        '<p>GLASS-seq profiles chosen transcripts in a dissected mouse-brain region via a ligated probe reporter.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((read_spec('Sequencing output', None,
                                   'Ligated probe identity for transcript counts and X/Y barcodes for the dissected region', 'undetermined'),),
                        'Optical imaging locates the dissected region. The abstract leaves physical '
                        'read assignments, exact sequence positions '
                        'and acquisition lengths open.'),
        '<h2>From the RNA-bound probes to the region-indexed reporter</h2>',
        workflow_panel(retained),
        '<details><summary>Reported probe and PCR handoffs</summary>',
        info(SOURCE), workflow_panel(workflow_from_protocol_graph(graph, "indexed_library")),
        '</details></main>',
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
