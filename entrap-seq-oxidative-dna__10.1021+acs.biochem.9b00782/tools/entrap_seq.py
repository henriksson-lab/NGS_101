"""Private enTRAP-seq workflow for the published mouse DNA preparation."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      workflow_from_protocol_graph, workflow_panel)
from illumina import INDEX1_PRIMER, P7_RC, TRUSEQ_P5_FULL, TRUSEQ_READ1
from protocol_graph import DepositedReadLayout, Disposition, InputRole as R, MaterialKind as K, ProtocolGraph
from protocol_graph import SequencingPlan, SourceItem, StepKind as S, Terminal

PAGE_FILE = "entrap-seq.html"
SI = "https://doi.org/10.1021/acs.biochem.9b00782.s001"
SOURCE = "Fang and Zou, published Supporting Information, pp. S2–S3 and Table S2"
VENDOR_ADAPTER_PDF = "N805_N806_N807_N808_VAHTS_DNA_Adapters_Set3-Set6.pdf"
VENDOR_REFERENCE = ("2017 Vazyme catalogue, DNA-Seq kits, and Vazyme N805–N808 adapter "
                    "sheet, Application and Sequence")
ENRICHED_ARCHIVE = DepositedReadLayout(
    "SRR10067370", (("Read 1", 150), ("Read 2", 150)),
    "https://www.ncbi.nlm.nih.gov/sra/SRR10067370",
)
INPUT_ARCHIVE = DepositedReadLayout(
    "SRR10067369", (("Read 1", 150), ("Read 2", 150)),
    "https://www.ncbi.nlm.nih.gov/sra/SRR10067369",
)


def selected_spike_window():
    parts = (
        Segment("Spike-in 5′ interval", "TGTTCATCATGGGTC"),
        Segment("8-oxoG", "G", note="Physical 8-oxoguanine at the printed /OG/ position."),
        Segment("Spike-in 3′ interval", "TCGGTATATCAGCT"),
    )
    return Scene.duplex(parts, bottom=complement_segments(parts), label="Local OG sequence 1 spike-in window")


def genomic_dna(*, spiked=False, lesion=False):
    head = Segment("Genomic interval before the selected position", "N" * 10, placeholder=True)
    position = Segment("Selected position", "G" if lesion else "N", placeholder=not lesion,
                       note="Physical 8-oxoG" if lesion else "")
    tail = Segment("Genomic interval after the selected position", "N" * 10, placeholder=True)
    scene = Scene.duplex((head, position, tail), label="Representative mouse genomic duplex")
    if lesion:
        scene.mark("top", position.name, "Physical 8-oxoG")
    if spiked:
        spike = selected_spike_window()
        scene.strand("spike_top", spike.strands["top"].segs, label="Separate synthetic OG spike-in")
        scene.anneal("spike_bottom", spike.strands["bottom"].segs, to="spike_top",
                     pair=("Spike-in 5′ interval'", "Spike-in 5′ interval"), label="")
        scene.blank("spike_top")
    return scene


def genomic_view(state):
    """Display the retained genomic duplex from a scene with independent spike-in DNA."""
    strand = state.strands["top"]
    scene = Scene.duplex(strand.segs, bottom=state.strands["bottom"].segs, label=strand.label)
    for segment in strand.segs:
        if segment.note:
            scene.mark("top", segment.name, segment.note)
    return scene


def adapter_reference():
    """Conditional library architecture from the similarly named kit's vendor sheet."""
    return Construct((
        Segment("VAHTS universal arm", TRUSEQ_P5_FULL, inferred=True),
        Segment("Copied mouse genomic interval", "N" * 21, placeholder=True, inferred=True),
        Segment("VAHTS indexed adapter flank", INDEX1_PRIMER, inferred=True),
        Segment("Reference family i7 window", "N" * 8, placeholder=True, inferred=True),
        Segment("Outer adapter arm", P7_RC, inferred=True),
    ), name="VAHTS ND604 adapter family reference")


def recover(graph, key, template, label):
    reagent = graph.input(key + "_reagent", label, K.SELECTION)
    retained = graph.product(key + "_retained", label + " retained preparation", K.MOLECULAR,
                             state=template.state)
    other = graph.product(key + "_other", "Separated cleanup or wash fractions", K.WASTE)
    graph.react(key, label, S.CLEANUP, ((template, R.TEMPLATE), (reagent, R.SELECTION)),
                (retained, other))
    graph.discard(other, "Removed physical workup fractions; exact composition is unresolved.")
    return retained


def protocol_graph():
    graph = ProtocolGraph("enTRAP-seq — mouse genomic preparation", authority=SOURCE)
    gdna = graph.input("gdna", "Extracted mouse embryonic fibroblast genomic DNA",
                       K.MOLECULAR, primary=True)
    nuclease = graph.input("fragmentase", "NEBNext dsDNA Fragmentase", K.CATALYST)
    fragments = graph.product("fragments", "Fragmented genomic DNA", K.MOLECULAR,
                              state=genomic_dna())
    graph.react("fragment", "Fragment extracted genomic DNA", S.FRAGMENTATION,
                ((gdna, R.TEMPLATE), (nuclease, R.CATALYST)), (fragments,))
    cleaned = recover(graph, "fragment_cleanup", fragments, "CMPure fragment cleanup")
    spike = graph.input("spike", "Source model spike-in mixture", K.MOLECULAR,
                        state=selected_spike_window())
    mixture = graph.product("spiked", "Genomic fragments with separately added model DNA",
                            K.MOLECULAR, state=genomic_dna(spiked=True))
    graph.react("spike_in", "Add the model DNA spike-ins to the genomic fragments", S.POOL,
                ((cleaned, R.TEMPLATE), (spike, R.TEMPLATE)), (mixture,))
    untreated = graph.product("untreated", "Selected preparation without Fpg", K.MOLECULAR,
                              state=mixture.state)
    control = graph.product("fpg_input", "Separate preparation allocated for the Fpg control",
                            K.MOLECULAR)
    graph.react("allocate_control", "Separate the Fpg control from the untreated preparation",
                S.SPLIT, ((mixture, R.TEMPLATE),), (untreated, control))
    graph.mark_terminal(Terminal(control.id, Disposition.UNRESOLVED,
                                 "The paired Fpg library route is outside this preview."))
    input_dna = graph.product("input", "Matched input DNA", K.MOLECULAR, state=mixture.state)
    enriched_input = graph.product("capture_input", "DNA allocated to affinity enrichment",
                                   K.MOLECULAR, state=mixture.state)
    graph.react("allocate_input", "Reserve the matched input before affinity capture", S.SPLIT,
                ((untreated, R.TEMPLATE),), (input_dna, enriched_input))
    trap = graph.input("trap", "Source K249Q hOGG1 affinity reagent", K.MOLECULAR)
    blocking_dna = graph.input("blocking_dna", "Separately added pcDNA3.1 blocking DNA", K.MOLECULAR)
    complexes = graph.product("complexes", "Affinity-bound and unbound DNA populations",
                              K.MOLECULAR, state=mixture.state)
    graph.react("bind", "Incubate the fragments with the affinity reagent and blocking DNA",
                S.BINDING, ((enriched_input, R.TEMPLATE), (trap, R.STRUCTURAL),
                            (blocking_dna, R.STRUCTURAL)), (complexes,), changes_molecule=False)
    beads = graph.input("magnetic_beads", "MagneHis Ni-particles", K.SELECTION)
    bound = graph.product("bound", "Bead-associated complexes", K.MOLECULAR,
                          state=genomic_dna(spiked=True, lesion=True))
    flow = graph.product("flow", "Removed binding supernatant", K.WASTE)
    graph.react("capture", "Capture affinity complexes and remove the supernatant",
                S.AFFINITY_CAPTURE, ((complexes, R.TEMPLATE), (beads, R.SELECTION)), (bound, flow))
    graph.discard(flow, "Physical supernatant removal.")
    washed = recover(graph, "wash", bound, "Magnetic wash")
    elution = graph.input("imidazole", "Imidazole elution buffer", K.SELECTION)
    eluted = graph.product("eluted", "Affinity eluate", K.MOLECULAR, state=washed.state)
    beads_remaining = graph.product("beads_remaining", "Bead fraction after elution", K.WASTE)
    graph.react("elute", "Elute DNA-containing complexes", S.CLEANUP,
                ((washed, R.TEMPLATE), (elution, R.SELECTION)), (eluted, beads_remaining))
    graph.discard(beads_remaining, "Separated beads after elution.")
    enriched = recover(graph, "eluate_cleanup", eluted, "CMPure eluate cleanup")
    reference = adapter_reference()
    for key, sample in (("input", input_dna), ("enriched", enriched)):
        kit = graph.input(key + "_kit", "Vazyme NP604 DNA library kit", K.MOLECULAR)
        state = (Scene.duplex(list(reference), label="INFERRED — Vazyme ND604 library reference")
                 if key == "enriched" else None)
        amplified = graph.product(key + "_amplified", "Amplified library material", K.MOLECULAR,
                                  state=state, inferred=(key == "enriched"))
        graph.react(key + "_library_prep", "Construct and amplify the NP604 library",
                    S.MAGIC, ((sample, R.TEMPLATE), (kit, R.STRUCTURAL)), (amplified,),
                    reason="The study delegates library preparation to NP604. The manufacturer "
                           "lists the exact written product name under ND604. Its adapter sheet "
                           "gives a reference architecture. The study kit revision, installed "
                           "adapter family and intermediate geometry remain open.")
        first = graph.input(key + "_size_first_beads", "0.55× VAHTS N411 beads", K.SELECTION)
        supernatant = graph.product(key + "_size_supernatant", "First-cut supernatant",
                                     K.MOLECULAR, state=amplified.state, inferred=True)
        large = graph.product(key + "_large_fraction", "First-cut bead-bound fraction", K.WASTE)
        graph.react(key + "_size_first", "INFERRED — retain supernatant after the first size cut",
                    S.CLEANUP, ((amplified, R.TEMPLATE), (first, R.SELECTION)),
                    (supernatant, large), source=SOURCE)
        graph.discard(large, "Outside the selected double-sided bead fraction.")
        second = graph.input(key + "_size_second_beads", "Additional 0.2× VAHTS N411 beads",
                             K.SELECTION)
        selected = graph.product(key + "_size_selected", "Recovered 300–500 bp library",
                                 K.MOLECULAR, state=supernatant.state, inferred=True)
        small = graph.product(key + "_small_fraction", "Second-cut supernatant", K.WASTE)
        graph.react(key + "_size_selection", "INFERRED — recover the second bead-bound fraction",
                    S.CLEANUP, ((supernatant, R.TEMPLATE), (second, R.SELECTION)),
                    (selected, small), source=SOURCE)
        graph.discard(small, "Outside the selected double-sided bead fraction.")
        library = graph.product(key + "_library", "Retained production library", K.LIBRARY,
                                state=selected.state)
        assay = graph.product(key + "_electrophoresis", "Capillary electrophoresis aliquot", K.QC)
        graph.react(key + "_library_qc", "Allocate separate library size verification",
                    S.SPLIT, ((selected, R.TEMPLATE),), (library, assay), changes_molecule=False)
        graph.mark_terminal(Terminal(assay.id, Disposition.QC, "Independent analytical allocation."))
        run_source = "Published enTRAP-seq Supporting Information, p. S3, genomic DNA library construction"
        platform = graph.input(key + "_platform", "Illumina HiSeq X Ten",
                               K.CONDITION, source=run_source)
        submitted = graph.product(key + "_submitted", "Retained production library at sequencing",
                                  K.LIBRARY, state=library.state)
        graph.react(key + "_submit", "Submit the retained genomic library for sequencing",
                    S.GENERIC, ((library, R.TEMPLATE), (platform, R.CONDITION)), (submitted,),
                    changes_molecule=False, source=run_source)
        graph.declare_reviewed_scope((platform.id, key + "_submit", submitted.id), run_source)
        graph.declare_reviewed_scope((
            kit.id, first.id, key + "_size_first", second.id, key + "_size_selection",
            key + "_library_qc", key + "_library_prep",
        ), run_source)
        archive = ENRICHED_ARCHIVE if key == "enriched" else INPUT_ARCHIVE
        sequence = SequencingPlan(
            acquired_roles=("Read 1", "Read 2"), deposited_reads=(archive,),
            read_uses={"Read 1": "Map one end of the selected mouse genomic fragment",
                       "Read 2": "Map the opposite end of the fragment"},
            limitation="The matched archive stores 150 bases per mate. Instrument cycles, "
                       "occupied primer sites and index acquisition remain open.")
        graph.sequence(submitted, sequence)
    graph.declare_reviewed_scope((
        "gdna", "fragmentase", "fragment", "fragment_cleanup_reagent", "fragment_cleanup",
        "spike", "spike_in", "allocate_control", "allocate_input", "trap", "blocking_dna",
        "bind", "magnetic_beads", "capture", "wash_reagent", "wash", "imidazole", "elute",
        "eluate_cleanup_reagent", "eluate_cleanup",
    ), SOURCE)
    graph.add_source_item(SourceItem(
        "library_method", "Study-era NP604 library preparation",
        "Exact adapter, primer and acquisition geometry remains open."))
    return graph


def render_page():
    from page import head
    import seqprimers as sp

    graph = protocol_graph()
    title = "enTRAP-seq"
    starting = genomic_view(graph.materials["capture_input"].state)
    route = Workflow(MolecularState("Fragmented mouse genomic DNA allocated to enrichment",
                                    tuple(starting.rows())), track_graph=False)
    for key, label, caption in (
        ("bound", "Affinity capture enriches fragments containing 8-oxoG",
         "A synthetic OG spike-in accompanies the genomic preparation as a separate molecule. "
         "The selected genomic site is illustrative."),
        ("eluate_cleanup_retained", "The affinity eluate supplies the recovered genomic DNA",
         "The enriched DNA becomes the production-library input."),
        ("enriched_amplified", "The recovered DNA acquires sequencing arms",
         "The conditional manufacturer architecture shows the stated kit family’s read flank "
         "and an index window. The physical lesion and the identity of the copied base are unassigned here."),
        ("enriched_size_selected", "Size selection retains the library used for acquisition",
         "The separate electrophoresis aliquot measures size distribution."),
    ):
        state = graph.materials[key].state
        if "spike_top" in state.strands:
            state = genomic_view(state)
        route.react(label, state.rows(), name=label, note=caption)

    reference_primer = sp.SeqPrimer("Read 1", "VAHTS reference Read 1 site", TRUSEQ_READ1,
                                    source=VENDOR_REFERENCE)
    return "\n".join((
        head(title), '<main class="wrap"><h1>' + title + '</h1>',
        '<p><a href="01_entrap-seq.html">Research notes</a></p>',
        '<p>Affinity enrichment marks genomic fragments for recovery. Sequencing maps the '
        'copied mouse DNA, and coverage relative to the controls locates enriched regions.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table((
            sp.read_spec("Read 1", "150 stored", "One end of the copied genomic fragment", "include"),
            sp.read_spec("Read 2", "150 stored", "Opposite end of the copied fragment", "include"),
        ), "Matched MEF_enrich_1, SRR10067370, stores 150 bases per mate on HiSeq X Ten. "
           "Instrument cycles and acquired index roles remain open."),
        sp.diagram(adapter_reference(), (reference_primer,),
                   "INFERRED — manufacturer ND604 reference, with a checked Read 1 site"),
        '<p>The article and sample deposit print NP604. Vazyme lists the same named '
        'kit as ND604. The diagram shows one compatible adapter family. The installed '
        'adapter, index member, occupied Read 2 primer and native junctions remain open.</p>',
        '<h2>From the enriched DNA fraction to the sequenced library</h2>',
        workflow_panel(route),
        '<details><summary>Full enriched library preparation and size QC</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "enriched_submitted")), '</details>',
        '<details><summary>Independent matched input library</summary>',
        f'<p>The unenriched, no-Fpg control MEF_input_1 has its own HiSeq X Ten run, '
        f'<a href="{INPUT_ARCHIVE.source_url}">{INPUT_ARCHIVE.accession}</a>, which stores '
        '150 bases per mate. It provides the baseline for the enriched-fragment comparison.</p>',
        workflow_panel(workflow_from_protocol_graph(graph, "input_submitted")), '</details>', "</main>",
    ))


def selftest():
    from checks import Check
    from storage import sources_root

    graph = protocol_graph()
    check = Check()
    check("The matched input bypasses affinity capture",
          graph.steps["input_library_prep"].inputs[0].material, "input")
    check("Enriched library prep consumes the recovered eluate",
          graph.steps["enriched_library_prep"].inputs[0].material, "eluate_cleanup_retained")
    check("Genomic material and spike-in occupy separate duplex groups",
          tuple(graph.materials["bound"].state.strands), ("top", "bottom", "spike_top", "spike_bottom"))
    check("Size selection preserves the conditional genomic library view",
          graph.materials["enriched_submitted"].state is graph.materials["enriched_amplified"].state, True)
    check("Matched sequencing archive belongs to the enriched library",
          graph.sequencing["enriched_submitted"].deposited_reads, (ENRICHED_ARCHIVE,))
    check("The untreated unenriched archive belongs to the independent input library",
          graph.sequencing["input_submitted"].deposited_reads, (INPUT_ARCHIVE,))
    sheet = sources_root() / Path(__file__).resolve().parents[1].name / (VENDOR_ADAPTER_PDF + ".txt")
    if sheet.is_file():
        original = sheet.read_text()
        parts = list(adapter_reference())
        check("Conditional adapter arms and index width match the manufacturer sheet",
              (parts[0].top in original and parts[2].top + "I" * len(parts[3]) + parts[4].top in original),
              True)
    else:
        check.skip("Conditional adapter sequence sourcing", "cached manufacturer sheet unavailable")
    check("The source remains private", graph.publishable, False)
    check.report()
