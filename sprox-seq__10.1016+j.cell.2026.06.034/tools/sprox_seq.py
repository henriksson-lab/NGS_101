"""Source-qualified Sprox-seq RNA library handoff."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, feature, revcomp, workflow_from_protocol_graph, workflow_panel
from endprep import EndPreparedDuplex, dA_tailed_scene
from illumina import P5, P7_RC, TRUSEQ_READ1, TRUSEQ_READ2
from pcr import PCRGeometry
from page import head, info
from protocol_graph import (
    DepositedReadLayout, Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
    SourceItem, StepKind, Terminal,
)

PAGE_FILE = "sprox-seq.html"
TITLE = "Sprox-seq RNA library handoff"
SOURCE = "Wang, Xia et al., Cell (2026), DOI 10.1016/j.cell.2026.06.034, STAR Methods"
VISIUM_REFERENCE = "10x Visium CG000239 Rev F, Step 5 read structure and Appendix Reagent & Library Construction diagrams"
RNA_DEPOSIT = DepositedReadLayout(
    "SRR34894003", (("Read 1", 28), ("Read 2", 90)),
    "https://www.ncbi.nlm.nih.gov/sra/SRR34894003",
)

READ_CYCLES = {
    "Read 1": 28,
    "Index 1 (i7)": 10,
    "Index 2 (i5)": 10,
    "Read 2": 90,
}
READ_ROLES = {
    "Read 1": "Visium reference 16-base spatial barcode followed by a 12-base molecular identifier",
    "Index 1 (i7)": "Sample identifier read from the i7 index region",
    "Index 2 (i5)": "Sample identifier read from the i5 index region",
    "Read 2": "RNA-derived cDNA insert for expression mapping",
}


def rna_reference_insert():
    return (
        Segment("Visium read 1 partial handle", TRUSEQ_READ1[11:], inferred=True),
        Segment("Spatial barcode", "N" * 16, placeholder=True,
                feature=feature("sprox_rna.spot", "spatial_barcode", "unknown")),
        Segment("Molecular UMI", "N" * 12, placeholder=True,
                feature=feature("sprox_rna.umi", "umi", "random")),
        Segment("Capture poly(dT)", "T" * 30, inferred=True),
        Segment("Capture anchor", "VN", placeholder=True),
        Segment("Retained RNA-derived cDNA interval", "X" * 24, placeholder=True),
    )


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    source = f"{SOURCE}, Sprox-seq on 10x Visium platform"
    amplified = graph.input(
        "amplified_material", "Amplified tissue-derived cDNA and proximity products",
        MaterialKind.MOLECULAR, primary=True, source=source)
    beads = graph.input(
        "spriselect", "Published 0.6× SPRIselect separation",
        MaterialKind.SELECTION, source=source)
    cdna_view = Scene.duplex(rna_reference_insert(), label="INFERRED — selected Visium-compatible cDNA interval")
    cdna = graph.product("rna_fraction", "Bead fraction containing mRNA-derived cDNA",
                         MaterialKind.MOLECULAR, state=cdna_view, inferred=True)
    proximity = graph.product("proximity_fraction", "Separate proximity-product supernatant",
                              MaterialKind.MOLECULAR)
    graph.react("separate_libraries", "Separate amplified material into two library inputs",
                StepKind.CLEANUP, ((amplified, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (cdna, proximity), changes_molecule=False, source=source)
    graph.mark_terminal(Terminal(
        proximity.id, Disposition.UNRESOLVED,
        "Transferred to the independent proximity-library preparation outside this view."))
    graph.declare_reviewed_scope((amplified.id, beads.id, 'separate_libraries'), source)
    rna_library = finish_visium_rna_library(graph, cdna, source)
    sequencing = f"{SOURCE}, Next generation sequencing"
    instrument = graph.input("nextseq", "Illumina NextSeq 2000, P3 200-cycle reagent kit",
                             MaterialKind.CONDITION, source=sequencing)
    phix = graph.input("phix", "Separate PhiX sequencing control library",
                       MaterialKind.LIBRARY, source=sequencing)
    loaded = graph.product("loaded_rna", "Sprox-seq RNA library with 1% v/v PhiX",
                           MaterialKind.LIBRARY, state=rna_library.state, inferred=rna_library.inferred)
    graph.react("load_rna", "Load the RNA library with 1% v/v PhiX",
                StepKind.POOL, ((rna_library, InputRole.TEMPLATE),
                                (phix, InputRole.TEMPLATE),
                                (instrument, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=sequencing)
    graph.declare_reviewed_scope((instrument.id, phix.id, "load_rna", loaded.id), sequencing)
    graph.sequence(loaded, SequencingPlan(
        acquired_roles=tuple(READ_CYCLES), read_lengths=READ_CYCLES,
        read_uses=READ_ROLES, deposited_reads=(RNA_DEPOSIT,),
        limitation="The publisher proof specifies the RNA cycle mask. The Visium guide gives "
                   "the corresponding read assignments. Exact study index members and occupied sites remain open."))
    graph.add_source_item(SourceItem(
        "visium_revision", "Exact source-qualified Visium preparation and library geometry",
        "Publisher proof STAR Methods and the referenced Visium User Guide."))
    return graph



def finish_visium_rna_library(graph, cdna, source):
    guide = source + "; " + VISIUM_REFERENCE + ", §§4.1–4.6 kit-family reference"
    insert = cdna.state.strands["top"].segs
    duplex = cdna.state
    prepared_ends = dA_tailed_scene(
        EndPreparedDuplex(Construct(insert), five_prime_phosphates=(None, None), overhang_inferred=True),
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
    indexed_view = Scene.duplex([
        Segment("P5 flow-cell arm", P5, inferred=True),
        Segment("i5 sample index", "N" * 10, placeholder=True,
                feature=feature("sprox_rna.i5", "sample_index", "unknown")),
        Segment("TruSeq Read 1 site", TRUSEQ_READ1, inferred=True),
        *insert[1:],
        Segment("Complementary TruSeq Read 2 site", revcomp(TRUSEQ_READ2), inferred=True),
        Segment("i7 sample index", "N" * 10, placeholder=True,
                feature=feature("sprox_rna.i7", "sample_index", "unknown")),
        Segment("Complementary P7 flow-cell arm", P7_RC, inferred=True),
    ], label="INFERRED — selected dual-index Visium reference library")
    transfer("index_visium_cdna", "Amplify and index the adapter-bearing library", StepKind.PCR,
             ((forward, InputRole.STRUCTURAL), (reverse, InputRole.STRUCTURAL),
              (enzyme, InputRole.CATALYST), (reagents, InputRole.STRUCTURAL)),
             geometry=PCRGeometry.unavailable(template.state,
                 reason="The guide reference assigns a single dual-index well. The study stock revision, selected primer orders and occupied contacts remain open."),
             state=indexed_view)
    beads = stock("visium_index_cleanup", "Post-index SPRIselect cleanup stock", MaterialKind.SELECTION)
    transfer("select_indexed_library", "Recover the final size-selected RNA library",
             StepKind.CLEANUP, ((beads, InputRole.SELECTION),), final=True)
    graph.declare_reviewed_scope(
        ('visium_fragment_mix', 'fragment_cdna', 'visium_first_cut',
         'select_fragment_supernatant', 'visium_fragment_cleanup', 'select_prepared_cdna',
         'visium_adapter', 'visium_ligase', 'visium_ligation_buffer', 'ligate_visium_adapters',
         'visium_ligation_cleanup', 'remove_unligated_adapters', 'visium_index_stock',
         'visium_index_inventory', 'visium_amplification_mix', 'visium_mix_inventory',
         'index_visium_cdna', 'visium_index_cleanup', 'select_indexed_library'), guide)
    return template


def render_page():
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing["loaded_rna"]
    start = graph.materials["rna_fraction"]
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ("select_prepared_cdna_output", "INFERRED — prepare and select cDNA fragments",
         "The selected barcode-bearing class retains the capture-primer region and its RNA-derived insert."),
        ("ligate_visium_adapters_output", "INFERRED — attach library adapters",
         "The cDNA interval persists. Occupied adapter bonds remain open."),
        ("loaded_rna", "INFERRED — index and recover the RNA library",
         "The Visium comparator retains the spatial barcode, molecule identifier and both sample-index regions."),
    ):
        output = graph.materials[key]
        retained.react(title, output.state.rows(), name=output.label, note=caption)
    return "".join((
        head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>',
        '<p><a href="01_source_pending.html">Research notes</a></p>',
        info("Private preview starting with the amplified material. The Visium RNA steps follow the "
             "CG000239 Rev F kit-family reference. The study guide revision, occupied contacts and "
             "separate proximity library remain open."),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((read_spec(read, plan.read_lengths[read], plan.read_uses[read], use)
                         for read, use in zip(READ_CYCLES, ("extract", "extract", "extract", "include"), strict=True)),
                        plan.limitation),
        info(f'The matched tonsil D1 RNA archive stores fixed 28- and 90-base mates on NextSeq 2000. '
             f'The two 10-cycle indexes come from the published run plan. '
             f'<a href="{RNA_DEPOSIT.source_url}">{RNA_DEPOSIT.accession}</a>'),
        '<h2>From the recovered mRNA-derived cDNA to the Visium RNA library</h2>',
        workflow_panel(retained),
        '<details><summary>Full library preparation and separate proximity fraction</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "loaded_rna")),
        '</details>',
        "</main>",
    ))


def selftest():
    import xml.etree.ElementTree as ET

    from checks import Check, Source, have
    from storage import sources_root
    from seqprimers import TRUSEQ, locate

    graph = protocol_graph()
    checks = Check()
    checks("Visium finishing consumes the retained RNA fraction",
           graph.steps["fragment_cdna"].inputs[0].material, "rna_fraction")
    checks("The RNA sequencing plan preserves the published cycle assignment",
           tuple(graph.sequencing["loaded_rna"].read_lengths.values()), (28, 10, 10, 90))
    checks("The retained cDNA interval and its identifiers match the selected reference state",
           [(part.feature.id, len(part.top))
            for part in graph.materials["loaded_rna"].state.strands["top"].segs
            if part.feature], [("sprox_rna.i5", 10), ("sprox_rna.spot", 16),
                               ("sprox_rna.umi", 12), ("sprox_rna.i7", 10)])
    reference = Construct(graph.materials["loaded_rna"].state.strands["top"].segs)
    contacts = [locate(reference, TRUSEQ[role]) for role in ("R1", "R2")]
    checks("Both candidate primers pair fully and face the expected retained intervals",
           [(contact.free5, contact.reads_from) for contact in contacts],
           [(0, "Spatial barcode"), (0, "Retained RNA-derived cDNA interval")])
    archive = Source(sources_root() / Path(__file__).resolve().parents[1].name
                     / "sra-SRX30024278-full.xml", RNA_DEPOSIT.source_url)
    if have(checks, archive):
        record = ET.parse(archive.path)
        run = record.find(f".//RUN[@accession='{RNA_DEPOSIT.accession}']")
        checks("Matched RNA archive retains fixed mates and the source platform",
               (record.findtext(".//INSTRUMENT_MODEL"),
                [(int(read.get("average")), float(read.get("stdev")))
                 for read in run.findall("./Statistics/Read")]),
               ("NextSeq 2000", [(bases, 0) for _, bases in RNA_DEPOSIT.reads]))
    checks("Open source item blocks publication",
           any("visium_revision" in problem for problem in graph.publication_problems()), True)
    checks.report()
