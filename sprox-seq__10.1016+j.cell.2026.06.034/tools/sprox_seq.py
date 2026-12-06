"""Source-qualified Sprox-seq RNA library handoff."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import (
    Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
    SourceItem, StepKind, Terminal,
)

PAGE_FILE = "sprox-seq.html"
TITLE = "Sprox-seq RNA library handoff"
SOURCE = "Wang, Xia et al., Cell (2026), DOI 10.1016/j.cell.2026.06.034, STAR Methods"
READ_CYCLES = {
    "Read 1": 28,
    "Index 1 (i7)": 10,
    "Index 2 (i5)": 10,
    "Read 2": 90,
}


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    source = f"{SOURCE}, Sprox-seq on 10x Visium platform"
    amplified = graph.input(
        "amplified_material", "Amplified tissue-derived cDNA and proximity products",
        MaterialKind.MOLECULAR, primary=True, source=source)
    beads = graph.input(
        "spriselect", "Published SPRIselect separation",
        MaterialKind.SELECTION, source=source)
    cdna = graph.product("rna_fraction", "Bead fraction containing mRNA-derived cDNA",
                         MaterialKind.MOLECULAR)
    proximity = graph.product("proximity_fraction", "Separate proximity-product supernatant",
                              MaterialKind.MOLECULAR)
    graph.react("separate_libraries", "Separate amplified material into two library inputs",
                StepKind.CLEANUP, ((amplified, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (cdna, proximity), changes_molecule=False, source=source)
    graph.mark_terminal(Terminal(
        proximity.id, Disposition.UNRESOLVED,
        "Transferred to the independent proximity-library preparation outside this view."))
    visium = graph.input("visium_preparation", "Study-cited Visium library preparation",
                         MaterialKind.CONDITION, source=source)
    rna_library = graph.product("rna_library", "Prepared Visium RNA sequencing library",
                                MaterialKind.LIBRARY)
    graph.react("prepare_rna_library", "Prepare the retained cDNA for sequencing",
                StepKind.MAGIC, ((cdna, InputRole.TEMPLATE), (visium, InputRole.CONDITION)),
                (rna_library,), source=source,
                reason="The article delegates finishing to Visium. CG000239 Rev F documents "
                       "the named kit family’s fragmentation and end preparation, adapter "
                       "ligation and sample-index PCR. The study guide revision and occupied "
                       "primer sites remain open.")
    sequencing = f"{SOURCE}, Next generation sequencing"
    instrument = graph.input("nextseq", "Illumina NextSeq 2000, P3 200-cycle reagent kit",
                             MaterialKind.CONDITION, source=sequencing)
    phix = graph.input("phix", "Separate PhiX sequencing control library",
                       MaterialKind.LIBRARY, source=sequencing)
    loaded = graph.product("loaded_rna", "Sprox-seq RNA library and PhiX loading mix",
                           MaterialKind.LIBRARY)
    graph.react("load_rna", "Load the RNA library with its sequencing control",
                StepKind.POOL, ((rna_library, InputRole.TEMPLATE),
                                (phix, InputRole.TEMPLATE),
                                (instrument, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=sequencing)
    graph.sequence(loaded, SequencingPlan(
        acquired_roles=tuple(READ_CYCLES), read_lengths=READ_CYCLES,
        limitation="Published RNA run cycles. Exact index members and occupied sites remain open."))
    graph.add_source_item(SourceItem(
        "visium_revision", "Exact source-qualified Visium preparation and library geometry",
        "Publisher proof STAR Methods and the referenced Visium User Guide."))
    return graph


def render_page():
    graph = protocol_graph()
    return "".join((
        head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>',
        '<p><a href="01_source_pending.html">Research notes</a></p>',
        info("Private preview starting with the amplified material. The Visium finishing "
             "chemistry and the separate proximity library need additional source review."),
        workflow_panel(workflow_from_protocol_graph(graph, "loaded_rna")),
        info("The RNA sequencing run uses 28 cycles for Read 1, 10 for i7, 10 for i5, "
             "and 90 for Read 2."),
        "</main>",
    ))


def selftest():
    from checks import Check

    graph = protocol_graph()
    checks = Check()
    checks("Visium finishing consumes the retained RNA fraction",
           graph.steps["prepare_rna_library"].inputs[0].material, "rna_fraction")
    checks("The RNA sequencing plan preserves the published cycle assignment",
           tuple(graph.sequencing["loaded_rna"].read_lengths.values()), (28, 10, 10, 90))
    checks("Open source item blocks publication",
           any("visium_revision" in problem for problem in graph.publication_problems()), True)
    checks.report()
