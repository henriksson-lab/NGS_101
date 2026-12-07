"""Source-qualified Sprox-seq RNA library handoff."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Scene, Segment, workflow_from_protocol_graph, workflow_panel
from endprep import EndPreparedDuplex, dA_tailed_scene
from pcr import PCRGeometry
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
    rna_library = finish_visium_rna_library(graph, cdna, source)
    sequencing = f"{SOURCE}, Next generation sequencing"
    instrument = graph.input("nextseq", "Illumina NextSeq 2000, P3 200-cycle reagent kit",
                             MaterialKind.CONDITION, source=sequencing)
    phix = graph.input("phix", "Separate PhiX sequencing control library",
                       MaterialKind.LIBRARY, source=sequencing)
    loaded = graph.product("loaded_rna", "Sprox-seq RNA library and PhiX loading mix",
                           MaterialKind.LIBRARY, state=rna_library.state, inferred=rna_library.inferred)
    graph.react("load_rna", "Load the RNA library with its sequencing control",
                StepKind.POOL, ((rna_library, InputRole.TEMPLATE),
                                (phix, InputRole.TEMPLATE),
                                (instrument, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=sequencing)
    graph.declare_reviewed_scope((instrument.id, phix.id, "load_rna", loaded.id), sequencing)
    graph.sequence(loaded, SequencingPlan(
        acquired_roles=tuple(READ_CYCLES), read_lengths=READ_CYCLES,
        limitation="Published RNA run cycles. Exact index members and occupied sites remain open."))
    graph.add_source_item(SourceItem(
        "visium_revision", "Exact source-qualified Visium preparation and library geometry",
        "Publisher proof STAR Methods and the referenced Visium User Guide."))
    return graph



def finish_visium_rna_library(graph, cdna, source):
    guide = source + "; Visium CG000239 Rev F §4.1–4.6, kit-family reference"
    insert = Segment("Retained cDNA interval", "XXXXXX", placeholder=True)
    duplex = Scene.duplex([insert])
    prepared_ends = dA_tailed_scene(
        EndPreparedDuplex((insert,), five_prime_phosphates=(None, None), overhang_inferred=True),
        label="INFERRED — cDNA ends in the Rev F kit reference",
    )
    template = cdna

    def stock(key, label, kind, *, state=None):
        return graph.input(key, label, kind, inferred=True, source=guide, state=state)

    def transfer(key, label, kind, inputs, *, geometry=None, state=None, final=False):
        nonlocal template
        material_kind = MaterialKind.LIBRARY if final else MaterialKind.MOLECULAR
        product = graph.product(key + "_output", label, material_kind, inferred=True,
                                source=guide, state=state if state is not None else template.state)
        outputs = (product,)
        if kind is StepKind.CLEANUP:
            remainder = graph.product(key + "_excluded", "Fraction excluded in this guide view",
                                      MaterialKind.WASTE, inferred=True, source=guide)
            outputs += (remainder,)
        graph.react(key, "INFERRED — " + label, kind,
                    ((template, InputRole.TEMPLATE), *inputs), outputs,
                    source=guide, geometry=geometry)
        if kind is StepKind.CLEANUP:
            graph.discard(remainder, "Excluded by the guide's physical transfer.")
        template = product

    fragment_mix = stock("visium_fragment_mix", "Visium fragmentation and end-preparation mix",
                         MaterialKind.CATALYST)
    transfer("fragment_cdna", "Fragment, end-repair and A-tail retained Visium cDNA", StepKind.FRAGMENTATION,
             ((fragment_mix, InputRole.CATALYST),), state=prepared_ends)
    first_cut = stock("visium_first_cut", "SPRIselect for the first 0.6× cut", MaterialKind.SELECTION)
    transfer("select_fragment_supernatant", "Transfer the first-cut supernatant",
             StepKind.CLEANUP, ((first_cut, InputRole.SELECTION),))
    beads = stock("visium_fragment_cleanup", "SPRIselect for the cumulative 0.8× cut",
                  MaterialKind.SELECTION)
    transfer("select_prepared_cdna", "Elute the selected fragments from the second bead fraction",
             StepKind.CLEANUP, ((beads, InputRole.SELECTION),))

    adapter_stock = Scene()
    adapter_stock.strand("Visium adaptor stock", [
        Segment("Unassigned stock", "[ordered oligos and ligating ends unassigned]", placeholder=True),
    ])
    adapter = stock("visium_adapter", "Visium adaptor stock; ordered sequence unassigned",
                    MaterialKind.ADAPTER, state=adapter_stock)
    ligase = stock("visium_ligase", "Visium reference DNA ligase", MaterialKind.CATALYST)
    buffer = stock("visium_ligation_buffer", "Visium reference ligation buffer", MaterialKind.CONDITION)
    transfer("ligate_visium_adapters", "Ligate adapters to selected fragments", StepKind.LIGATION,
             ((adapter, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST),
              (buffer, InputRole.CONDITION)),
             geometry=AdapterLigationGeometry.unavailable(
                 "The kit-family guide identifies the selected A-tailed precursor. "
                 "Study-specific adapter ends and occupied bonds remain open.",
                 template.state, adapter.state), state=duplex)
    beads = stock("visium_ligation_cleanup", "Post-ligation SPRIselect cleanup stock",
                  MaterialKind.SELECTION)
    transfer("remove_unligated_adapters", "Recover library DNA after adapter cleanup",
             StepKind.CLEANUP, ((beads, InputRole.SELECTION),))

    indexes = stock("visium_index_stock", "Dual Index Plate TT Set A well allocation",
                    MaterialKind.MOLECULAR)
    forward = graph.product("visium_forward_primer", "Forward primer role of that index well",
                            MaterialKind.OLIGO, inferred=True)
    reverse = graph.product("visium_reverse_primer", "Reverse primer role of the same index well",
                            MaterialKind.OLIGO, inferred=True)
    graph.react("visium_index_inventory", "INFERRED — track primer roles from the guide's one index well",
                StepKind.GENERIC, ((indexes, InputRole.TEMPLATE),), (forward, reverse),
                changes_molecule=False, source=guide)
    mix = stock("visium_amplification_mix", "Visium Amp Mix allocation", MaterialKind.MOLECULAR)
    enzyme = graph.product("visium_pcr_enzyme", "Polymerase in the same Amp Mix allocation",
                           MaterialKind.CATALYST, inferred=True)
    reagents = graph.product("visium_pcr_reagents", "Other co-present Amp Mix components",
                             MaterialKind.MOLECULAR, inferred=True)
    graph.react("visium_mix_inventory", "INFERRED — track contributions of the guide Amp Mix",
                StepKind.GENERIC, ((mix, InputRole.TEMPLATE),), (enzyme, reagents),
                changes_molecule=False, source=guide)
    transfer("index_visium_cdna", "Amplify and index the adapter-bearing library", StepKind.PCR,
             ((forward, InputRole.STRUCTURAL), (reverse, InputRole.STRUCTURAL),
              (enzyme, InputRole.CATALYST), (reagents, InputRole.STRUCTURAL)),
             geometry=PCRGeometry.unavailable(template.state,
                 reason="The guide reference assigns a single dual-index well. The study stock revision, selected primer orders and occupied contacts remain open."))
    beads = stock("visium_index_cleanup", "Post-index SPRIselect cleanup stock", MaterialKind.SELECTION)
    transfer("select_indexed_library", "Recover the final size-selected RNA library",
             StepKind.CLEANUP, ((beads, InputRole.SELECTION),), final=True)
    return template


def render_page():
    graph = protocol_graph()
    return "".join((
        head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>',
        '<p><a href="01_source_pending.html">Research notes</a></p>',
        info("Private preview starting with the amplified material. The Visium RNA steps follow the "
             "CG000239 Rev F kit-family reference. The study guide revision, occupied contacts and "
             "separate proximity library remain open."),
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
           graph.steps["fragment_cdna"].inputs[0].material, "rna_fraction")
    checks("The RNA sequencing plan preserves the published cycle assignment",
           tuple(graph.sequencing["loaded_rna"].read_lengths.values()), (28, 10, 10, 90))
    checks("Open source item blocks publication",
           any("visium_revision" in problem for problem in graph.publication_problems()), True)
    checks.report()
