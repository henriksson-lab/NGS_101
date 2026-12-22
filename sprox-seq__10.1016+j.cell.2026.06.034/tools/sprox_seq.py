"""Source-qualified Sprox-seq RNA library handoff."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp, workflow_from_protocol_graph, workflow_panel
from endprep import EndPreparedDuplex, dA_tailed_scene
from illumina import INDEX1_PRIMER, P5, P7, P7_RC, STEM_COMPLEMENT, TRUSEQ_READ1, TRUSEQ_READ2
from seqprimers import TRUSEQ
from pcr import PCRGeometry, PCRPrimer
from page import head, info
from protocol_graph import (
    DepositedReadLayout, Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
    SourceCoverage, SourceItem, StepKind, Terminal,
)

PAGE_FILE = "sprox-seq.html"
TITLE = "Sprox-seq RNA library handoff"
SOURCE = "Wang, Xia et al., Cell 189:6153 (2026), DOI 10.1016/j.cell.2026.06.034, PMC13825199 STAR Methods"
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
    "Read 1": "extract",
    "Index 1 (i7)": "demultiplex",
    "Index 2 (i5)": "demultiplex",
    "Read 2": "include",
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
        library=Construct(loaded.state.strands["top"].segs), primers=SEQ_PRIMERS,
        acquired_roles=tuple(READ_CYCLES), read_lengths=READ_CYCLES,
        read_uses=READ_ROLES, deposited_reads=(RNA_DEPOSIT,),
        limitation="The published STAR Methods give the RNA cycle plan. The Visium guide gives "
                   "the corresponding read assignments. The study's index wells are not reported."))
    graph.add_source_item(SourceItem(
        "visium_revision", "Exact source-qualified Visium preparation and library geometry",
        "Publisher proof STAR Methods and the referenced Visium User Guide."))
    # Reviewed 2026-12-20 against the published author manuscript (PMC13825199, "Sprox-seq on
    # 10x Visium platform" and Key Resources Table): standard Visium instructions for the cDNA
    # library. Standard vendor chemistry (user rule 2026-12-20): CG000239 Rev F oligo patterns
    # drawn as inferred; no exact study revision is required.
    graph.cover_source_item(SourceCoverage("visium_revision", "modelled", "index_visium_cdna"))
    return graph



# Standard Visium RNA finishing. The published Methods (PMC13825199, "Sprox-seq on 10x Visium
# platform") state that "standard Visium instructions were followed" for the cDNA library and the
# Key Resources Table lists PN-1000187/PN-1000196. Under the 2026-12-20 vendor-chemistry rule the
# adaptor and Dual Index TT Set A primer patterns are drawn from CG000239 Rev F Appendix pp. 70-71
# as inferred; the study's guide revision and index well are not reported.
ADAPTER_TOP = INDEX1_PRIMER                       # Rev F p71 PN-2000094 top, 5'-GATCGG...CAC-3'
ADAPTER_BOTTOM = STEM_COMPLEMENT + "T"            # Rev F p71 bottom, printed 3'-TCTAGCCTTCTCG-5'
I5_SUFFIX = TRUSEQ_READ1[:24]                     # Rev F p71 i5 primer 3' arm ACACTCTTTCCC...GCTC
I7_SUFFIX = TRUSEQ_READ2[:21]                     # Rev F p71 i7 primer 3' arm GTGACTGGAGTTCAGACGTGT
SEQ_PRIMERS = (TRUSEQ["R1"], TRUSEQ["I1"], TRUSEQ["I2"], TRUSEQ["R2"])


def adapter_scene():
    sc = Scene()
    sc.strand("top", [Segment("Read 2 adaptor strand", ADAPTER_TOP, inferred=True)],
              label="INFERRED — Visium Read 2 adaptor, long strand")
    sc.anneal("bottom", [Segment("adaptor stem", ADAPTER_BOTTOM[:-1], inferred=True),
                         Segment("adaptor 3′ T", "T", inferred=True)],
              to="top", pair=("adaptor stem", "Read 2 adaptor strand"),
              label="INFERRED — short strand with 3′ T")
    sc.ligation_end("bottom", "adaptor 3′ T", kind="cohesive", polarity="3-prime",
                    owner="adapter", text="3′ T overhang")
    return sc


def ligated_scene(insert):
    sc = Scene()
    sc.strand("top", [*insert, Segment("dA junction", "A", inferred=True),
                      Segment("adaptor stem", ADAPTER_TOP[:12], inferred=True),
                      Segment("adaptor fork arm", ADAPTER_TOP[12:], inferred=True)],
              label="INFERRED — adaptor-ligated cDNA before indexing")
    bottom = [Segment("short adaptor stem", ADAPTER_BOTTOM[:-1], inferred=True),
              Segment("dT junction", "T", inferred=True),
              *complement_segments(list(insert))]
    sc.anneal("bottom", bottom, to="top", pair=("short adaptor stem", "adaptor stem"),
              label="INFERRED — strand with the short adaptor arm")
    sc.junction("top", "dA junction", "adaptor stem", "adaptor ligation")
    return sc


def index_primer(which):
    if which == "i5":
        return Construct([Segment("P5 arm", P5, inferred=True),
                          Segment("i5 sample index", "N" * 10, placeholder=True,
                                  feature=feature("sprox_rna.i5", "sample_index", "unknown")),
                          Segment("i5 primer 3′ arm", I5_SUFFIX, inferred=True)],
                         name="INFERRED Dual Index TT i5 primer")
    return Construct([Segment("P7 arm", P7, inferred=True),
                      Segment("i7 sample index", "N" * 10, placeholder=True,
                              feature=feature("sprox_rna.i7", "sample_index", "unknown")),
                      Segment("i7 primer 3′ arm", I7_SUFFIX, inferred=True)],
                     name="INFERRED Dual Index TT i7 primer")


def indexed_library(insert):
    return Construct([
        Segment("P5 flow-cell arm", P5, inferred=True),
        Segment("i5 sample index", "N" * 10, placeholder=True,
                feature=feature("sprox_rna.i5", "sample_index", "unknown")),
        Segment("TruSeq Read 1 site", TRUSEQ_READ1, inferred=True),
        *insert[1:],
        Segment("dA junction", "A", inferred=True),
        Segment("TruSeq Read 2 site complement", ADAPTER_TOP, inferred=True),
        Segment("i7 sample index", "N" * 10, placeholder=True,
                feature=feature("sprox_rna.i7", "sample_index", "unknown")),
        Segment("Complementary P7 flow-cell arm", P7_RC, inferred=True),
    ], name="INFERRED — dual-index Visium RNA library")


def finish_visium_rna_library(graph, cdna, source):
    guide = source + "; " + VISIUM_REFERENCE + ", §§4.1–4.6 and Appendix pp. 70–71"
    insert = cdna.state.strands["top"].segs
    prepared_ends = dA_tailed_scene(
        EndPreparedDuplex(Construct(insert), five_prime_phosphates=(None, None), overhang_inferred=True),
        label="INFERRED — end-repaired, dA-tailed cDNA fragment",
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
            remainder = graph.product(key + "_excluded", "Fraction excluded by the bead cut",
                                      MaterialKind.WASTE, inferred=True, source=guide)
            outputs += (remainder,)
        graph.react(key, "INFERRED — " + label, kind,
                    ((template, InputRole.TEMPLATE), *inputs), outputs,
                    source=guide, geometry=geometry, changes_molecule=kind is not StepKind.CLEANUP)
        if kind is StepKind.CLEANUP:
            graph.discard(remainder, "Excluded by the guide's physical transfer.")
        template = product

    fragment_mix = stock("visium_fragment_mix", "Visium fragmentation and end-preparation mix",
                         MaterialKind.CATALYST)
    transfer("fragment_cdna", "Fragment, end-repair and A-tail the cDNA", StepKind.FRAGMENTATION,
             ((fragment_mix, InputRole.CATALYST),), state=prepared_ends)
    first_cut = stock("visium_first_cut", "SPRIselect for the first 0.6× cut", MaterialKind.SELECTION)
    transfer("select_fragment_supernatant", "Keep the fragments left in the first-cut supernatant",
             StepKind.CLEANUP, ((first_cut, InputRole.SELECTION),))
    beads = stock("visium_fragment_cleanup", "SPRIselect for the cumulative 0.8× cut",
                  MaterialKind.SELECTION)
    transfer("select_prepared_cdna", "Recover the size-selected fragments from the second bead cut",
             StepKind.CLEANUP, ((beads, InputRole.SELECTION),))

    adapter = stock("visium_adapter", "Visium Read 2 adaptor (PN-2000094 pattern)",
                    MaterialKind.ADAPTER, state=adapter_scene())
    ligase = stock("visium_ligase", "Visium DNA ligase", MaterialKind.CATALYST)
    buffer = stock("visium_ligation_buffer", "Visium ligation buffer", MaterialKind.CONDITION)
    transfer("ligate_visium_adapters", "Ligate the Read 2 adaptor to the dA tail", StepKind.LIGATION,
             ((adapter, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST),
              (buffer, InputRole.CONDITION)),
             geometry=AdapterLigationGeometry.known(
                 "cohesive", adapter.state, template.state,
                 statement="CG000239 Rev F Appendix p71 prints the 3′ T adaptor and the ligated "
                           "product. The study followed standard Visium instructions."),
             state=ligated_scene(insert))
    beads = stock("visium_ligation_cleanup", "Post-ligation SPRIselect cleanup stock",
                  MaterialKind.SELECTION)
    transfer("remove_unligated_adapters", "Recover adaptor-ligated DNA from the bead cleanup",
             StepKind.CLEANUP, ((beads, InputRole.SELECTION),))

    indexes = stock("visium_index_stock", "One Dual Index Plate TT Set A well", MaterialKind.MOLECULAR)
    forward = graph.product("visium_forward_primer", "i5 primer of that index well",
                            MaterialKind.OLIGO, inferred=True, state=index_primer("i5"))
    reverse = graph.product("visium_reverse_primer", "i7 primer of the same index well",
                            MaterialKind.OLIGO, inferred=True, state=index_primer("i7"))
    graph.react("visium_index_inventory", "INFERRED — the index well supplies an i5 and an i7 primer",
                StepKind.GENERIC, ((indexes, InputRole.TEMPLATE),), (forward, reverse),
                changes_molecule=False, source=guide)
    mix = stock("visium_amplification_mix", "Visium Amp Mix allocation", MaterialKind.MOLECULAR)
    enzyme = graph.product("visium_pcr_enzyme", "Polymerase in the same Amp Mix allocation",
                           MaterialKind.CATALYST, inferred=True)
    reagents = graph.product("visium_pcr_reagents", "Other co-present Amp Mix components",
                             MaterialKind.MOLECULAR, inferred=True)
    graph.react("visium_mix_inventory", "INFERRED — the Amp Mix supplies the polymerase and other PCR reagents",
                StepKind.GENERIC, ((mix, InputRole.TEMPLATE),), (enzyme, reagents),
                changes_molecule=False, source=guide)
    library = indexed_library(insert)
    transfer("index_visium_cdna", "Sample-index PCR adds P5, P7 and both indexes", StepKind.PCR,
             ((forward, InputRole.STRUCTURAL), (reverse, InputRole.STRUCTURAL),
              (enzyme, InputRole.CATALYST), (reagents, InputRole.STRUCTURAL)),
             geometry=PCRGeometry.exact(
                 Construct(template.state.strands["top"].segs, name="Adaptor-ligated top strand"),
                 PCRPrimer(forward.label, forward.state.top(), 13, inferred=True),
                 PCRPrimer(reverse.label, reverse.state.top(), len(I7_SUFFIX), inferred=True),
                 statement="CG000239 Rev F Appendix p71: the i5 primer's last 13 bases pair with the "
                           "partial Read 1 handle and the i7 primer's 3′ arm with the adaptor fork."),
             state=Scene.duplex(list(library), label="INFERRED — dual-index Visium RNA library"))
    beads = stock("visium_index_cleanup", "Post-index double-sided SPRIselect stock", MaterialKind.SELECTION)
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
    from chemdraw import protocol_graph_panels
    from protocol_views import SequencingReadout, assemble_page

    graph = protocol_graph()
    omit = frozenset({"select_fragment_supernatant", "select_prepared_cdna",
                      "remove_unligated_adapters", "select_indexed_library", "load_rna"})
    parts = [
        head(TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{TITLE}</h1>',
        '<p>Sprox-seq measures surface proteins, protein pairs and mRNA on the same 10x Visium '
        'tissue section. After cDNA amplification a 0.6× SPRIselect cut separates the two '
        'products: mRNA-derived cDNA stays on the beads and becomes a standard Visium RNA '
        'library, while proximity-ligation products in the supernatant go to their own library. '
        'This page shows the RNA library. <a href="#sequencing-readout">Sequencing readout</a></p>',
        '<p><a href="https://doi.org/10.1016/j.cell.2026.06.034">Wang, Xia et al., Cell (2026)</a> · '
        '<a href="01_source_pending.html">Research notes</a></p>',
        info("INFERRED — The study states that standard Visium instructions were followed for the "
             "cDNA library. The adaptor, index-primer and flow-cell sequences are therefore drawn "
             "from the 10x CG000239 Rev F oligonucleotide appendix. The guide revision used and "
             "the index wells are not reported. The proximity library is not drawn here."),
        '<h2>From the bead-bound cDNA to the Visium RNA library</h2>',
        '<p>Fragmentation trims the amplified cDNA. The fragments that keep the Read 1 handle, '
        'spatial barcode and UMI are A-tailed, receive the Read 2 adaptor, and gain P5, P7 '
        'and both sample indexes in the index PCR.</p>',
        workflow_panel(workflow_from_protocol_graph(graph, "loaded_rna", omit_unchanged=omit)),
        '<details><summary>Full preparation graph, bead cuts and the separated proximity fraction</summary>',
        protocol_graph_panels(graph, collapse_precursors=True),
        '</details>',
        SequencingReadout(
            "loaded_rna",
            note=("Read 1 reads the spatial barcode and UMI, Read 2 reads the cDNA insert, and the "
                  "two index reads report the sample indexes. The matched tonsil D1 archive "
                  "SRR34894003 stores the two biological mates."),
            caption="INFERRED — dual-index Visium RNA library and its sequencing primers"),
        "</main>",
    ]
    return assemble_page(graph, parts)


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
    checks("The reviewed Visium hold is discharged for publication",
           graph.publication_problems(), [])
    checks("Index primers carry the Rev F appendix 3' arms",
           (graph.materials["visium_forward_primer"].state.top()[-24:],
            graph.materials["visium_reverse_primer"].state.top()[-21:]),
           ("ACACTCTTTCCCTACACGACGCTC", "GTGACTGGAGTTCAGACGTGT"))
    checks.report()
