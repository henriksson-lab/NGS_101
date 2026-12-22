"""Private enTRAP-seq workflow for the published mouse DNA preparation."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments, feature,
                      workflow_from_protocol_graph, workflow_panel)
from illumina import INDEX1_PRIMER, P5, P7, P7_RC, TRUSEQ_P5_FULL
from adapter_ligation import reported_adapter_end
from endprep import dA_tailed_scene, ligation_product_scene, repair_and_dA_tail
from pcr import PCRGeometry
from protocol_graph import DepositedReadLayout, Disposition, InputRole as R, MaterialKind as K, ProtocolGraph
from protocol_graph import (AnnotationSlot, SequencingPlan, SourceCoverage, SourceItem, StepKind as S,
                            Terminal)
import seqprimers as sp

PAGE_FILE = "entrap-seq.html"
SI = "https://doi.org/10.1021/acs.biochem.9b00782.s001"
SOURCE = "Fang and Zou, published Supporting Information, pp. S2–S3 and Table S2"
VENDOR_ADAPTER_PDF = "N805_N806_N807_N808_VAHTS_DNA_Adapters_Set3-Set6.pdf"
VENDOR_REFERENCE = ("2017 Vazyme catalogue, DNA-Seq kits, and Vazyme N805–N808 adapter "
                    "sheet, Application and Sequence")
VENDOR_KIT = ("VAHTS Universal DNA Library Prep Kit for Illumina (study NP604; vendor ND604), standard "
              "end-prep, TA-ligation and PCR workflow, inferred")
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


UNIVERSAL_ADAPTER = TRUSEQ_P5_FULL  # Vazyme sheet: Universal Adapter, printed 5′→3′
INDEXED_ADAPTER_HEAD = INDEX1_PRIMER  # Vazyme sheet: DNA Adapter 96-X before the IIIIIIII window
INDEX_FEATURE = feature("entrap.vahts_i7", "sample_index", "unknown")


def copied_insert(prefix=""):
    """Copied genomic interval after PCR; the base copied opposite 8-oxoG is unassigned."""
    return (
        Segment(prefix + "Genomic interval before the selected position", "N" * 10, placeholder=True),
        Segment(prefix + "Copied selected position", "N", placeholder=True,
                note="The base copied opposite the original lesion is unassigned."),
        Segment(prefix + "Genomic interval after the selected position", "N" * 10, placeholder=True),
    )


def adapter_reference(insert=None, d_a=None):
    """Library architecture from the VAHTS adapter sheet for the ND604 kit (inferred)."""
    insert = tuple(insert or copied_insert())
    d_a = d_a or Segment("Fragment 3′ dA", "A", inferred=True)
    return Construct((
        Segment("VAHTS Universal Adapter (P5 and Read 1 arm)", UNIVERSAL_ADAPTER, inferred=True),
        *insert, d_a,
        Segment("VAHTS DNA Adapter 96-X Read 2 arm", INDEXED_ADAPTER_HEAD, inferred=True),
        Segment("i7 index (96-X member unassigned)", "N" * 8, placeholder=True, inferred=True,
                feature=INDEX_FEATURE),
        Segment("VAHTS DNA Adapter 96-X P7 arm", P7_RC, inferred=True),
    ), name="INFERRED — VAHTS ND604 genomic library")


def add_library_prep(graph, key, sample, source):
    """Standard VAHTS ND604 end prep, Y-adapter ligation and PCR (inferred vendor chemistry)."""
    insert = list(genomic_view(sample.state).strands["top"].segs)
    end_mix = graph.input(key + "_end_prep_mix", "VAHTS end preparation and dA-tailing enzymes",
                          K.CATALYST, inferred=True, source=VENDOR_KIT)
    tailed = graph.product(key + "_tailed", "End-repaired, 5′-phosphorylated, dA-tailed fragments",
                           K.MOLECULAR, inferred=True, source=VENDOR_KIT,
                           state=dA_tailed_scene(repair_and_dA_tail(Construct(insert), inferred=True),
                                                 label="INFERRED — dA-tailed genomic fragment"))
    graph.react(key + "_end_prep", "INFERRED — repair the fragment ends and add one 3′ dA",
                S.END_REPAIR, ((sample, R.TEMPLATE), (end_mix, R.CATALYST)), (tailed,),
                source=VENDOR_KIT)
    stem = Segment("VAHTS adapter paired stem", UNIVERSAL_ADAPTER[-13:-1], inferred=True)
    d_t = Segment("Adapter 3′ dT", "T", inferred=True)
    d_a = tailed.state.strands["top"].segs[-1]
    opposite = Segment("VAHTS adapter paired stem (opposite end)", INDEXED_ADAPTER_HEAD[:12],
                       inferred=True)
    window = ligation_product_scene(Construct((stem, d_t, *insert, d_a, opposite)), insert[0].name,
                                    d_a.name, label="INFERRED — Y-adapter stems joined to the fragment")
    window.note("top", "Window on the paired adapter stems; the forked P5 and indexed P7 arms lie outside.")
    geometry = reported_adapter_end(
        "VAHTS indexed Y adapter", kind="cohesive", polarity="3-prime", terminal_sequence="T",
        substrate_scenes=(tailed.state,), inferred=True,
        statement="The Universal Adapter strand ends in a 3′ dT that pairs with the fragment dA.")
    adapter = graph.input(key + "_adapter", "VAHTS DNA Adapter 96-X (Universal + indexed strand; member unassigned)",
                          K.ADAPTER, state=geometry.scenes[0], inferred=True, source=VENDOR_REFERENCE)
    ligase = graph.input(key + "_ligase", "VAHTS ligation enzyme mix", K.CATALYST, inferred=True,
                         source=VENDOR_KIT)
    ligated = graph.product(key + "_ligated", "Adapter-ligated fragments", K.MOLECULAR,
                            state=window, inferred=True, source=VENDOR_KIT)
    graph.react(key + "_ligate", "INFERRED — ligate the indexed Y adapter to both dA ends", S.LIGATION,
                ((tailed, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST)), (ligated,),
                geometry=geometry, source=VENDOR_KIT)
    cleaned = recover(graph, key + "_ligation_cleanup", ligated, "Post-ligation bead cleanup")
    p5 = graph.input(key + "_p5_primer", "Outer P5 PCR primer (VAHTS primer mix, inferred)", K.OLIGO,
                     state=Construct([Segment("P5 PCR primer", P5, inferred=True)]),
                     inferred=True, source=VENDOR_KIT)
    p7 = graph.input(key + "_p7_primer", "Outer P7 PCR primer (VAHTS primer mix, inferred)", K.OLIGO,
                     state=Construct([Segment("P7 PCR primer", P7, inferred=True)]),
                     inferred=True, source=VENDOR_KIT)
    polymerase = graph.input(key + "_pcr_mix", "VAHTS HiFi amplification mix", K.CATALYST,
                             inferred=True, source=VENDOR_KIT)
    reference = adapter_reference(copied_insert(), Segment("Copied fragment 3′ dA", "A", inferred=True))
    amplified = graph.product(key + "_amplified", "Indexed library after PCR", K.MOLECULAR,
                              state=Scene.duplex(list(reference), label="INFERRED — VAHTS single-index library"),
                              chemical_state=reference, inferred=True, source=VENDOR_KIT)
    graph.react(key + "_library_pcr", "INFERRED — PCR copies the adapter-joined fragment between P5 and P7",
                S.PCR, ((cleaned, R.TEMPLATE), (p5, R.STRUCTURAL), (p7, R.STRUCTURAL),
                        (polymerase, R.CATALYST)), (amplified,), source=VENDOR_KIT,
                geometry=PCRGeometry.unavailable(cleaned.state, reason=(
                    "The outer P5 and P7 contacts lie on the forked adapter arms outside the drawn stem "
                    "window. Vazyme does not print the primer-mix sequences; standard P5/P7 outer "
                    "primers are inferred.")))
    graph.declare_reviewed_scope(tuple(key + suffix for suffix in (
        "_end_prep_mix", "_end_prep", "_adapter", "_ligase", "_ligate", "_ligation_cleanup_reagent",
        "_ligation_cleanup", "_p5_primer", "_p7_primer", "_pcr_mix", "_library_pcr")),
        VENDOR_KIT + "; " + VENDOR_REFERENCE)
    return amplified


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
    for key, sample in (("input", input_dna), ("enriched", enriched)):
        amplified = add_library_prep(graph, key, sample, SOURCE)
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
            first.id, key + "_size_first", second.id, key + "_size_selection",
            key + "_library_qc",
        ), run_source)
        archive = ENRICHED_ARCHIVE if key == "enriched" else INPUT_ARCHIVE
        sequence = SequencingPlan(
            library=adapter_reference(), primers=tuple(sp.TRUSEQ[k] for k in ("R1", "I1", "R2")),
            acquired_roles=("Read 1", "Read 2"), unassigned_roles=("Index 1 (i7)",),
            deposited_reads=(archive,),
            read_uses={"Read 1": "include", "Read 2": "include"},
            limitation="The matched archive stores 150 bases per mate on HiSeq X Ten. The Read 1, "
                       "Read 2 and i7 index contacts are inferred from the Vazyme adapter sheet; the "
                       "96-X adapter member and index acquisition are unassigned.")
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
    graph.cover_source_item(SourceCoverage(
        "library_method", "modelled", "enriched_amplified",
        reason="Reviewed 2026-12-22 against the published Biochemistry article and SI: the SI delegates "
               "library construction to the VAHTS Universal DNA Library Prep Kit for Illumina (NP604) "
               "'following the manufacturer's guidelines'. Under the 2026-12-20 standard-vendor-chemistry "
               "rule, the TruSeq-compatible VAHTS end prep, TA ligation of the indexed Y adapter "
               "(Vazyme N805-N808 sheet for ND604) and outer P5/P7 PCR are drawn as inferred with the kit "
               "named. The adapter member and PCR primer-mix sequences stay unassigned."))
    return graph


def render_page():
    from page import head, info
    from protocol_views import SequencingReadout, SourceRead, assemble_page

    graph = protocol_graph()
    graph.require_publishable()
    title = "enTRAP-seq"
    starting = genomic_view(graph.materials["capture_input"].state)
    route = Workflow(MolecularState("Fragmented mouse genomic DNA allocated to enrichment",
                                    tuple(starting.rows())), track_graph=False)
    for key, label, caption in (
        ("bound", "Affinity capture enriches fragments containing 8-oxoG",
         "Catalytically inactive K249Q hOGG1 binds the lesion noncovalently and is captured by its His tag. "
         "A synthetic OG spike-in accompanies the genomic preparation as a separate molecule; "
         "the selected genomic site is illustrative."),
        ("eluate_cleanup_retained", "The affinity eluate supplies the recovered genomic DNA",
         "The enriched DNA becomes the production-library input."),
        ("enriched_tailed", "INFERRED — the fragment ends are repaired and dA-tailed",
         "Standard VAHTS end preparation leaves 5′ phosphates and one 3′ dA on each strand."),
        ("enriched_ligated", "INFERRED — the indexed Y adapter joins both fragment ends",
         "The adapter 3′ dT pairs with the fragment dA. The window shows the paired adapter stems; "
         "the forked P5 and indexed P7 arms lie outside."),
        ("enriched_amplified", "INFERRED — PCR copies the full library between P5 and P7",
         "The copied fragment carries Read 1, Read 2 and the 8-base i7 window from the adapter. "
         "The base copied opposite the original lesion is unassigned."),
        ("enriched_size_selected", "Size selection retains the library used for acquisition",
         "The double-sided bead cut keeps the 300–500 bp fraction; a separate aliquot measures size."),
    ):
        state = graph.materials[key].state
        if "spike_top" in state.strands:
            state = genomic_view(state)
        route.react(label, state.rows(), name=label, note=caption)

    return assemble_page(graph, (
        head(title), f'<main class="wrap" data-protocol-complete="true"><h1>{title}</h1>',
        '<p>An engineered, catalytically inactive 8-oxoguanine DNA glycosylase (K249Q hOGG1) traps '
        'genomic fragments that carry 8-oxoG. Sequencing maps the copied mouse DNA, and coverage '
        'relative to the input and the Fpg-treated control locates enriched regions. '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        f'<p>Source: <a href="https://doi.org/10.1021/acs.biochem.9b00782">Fang and Zou, '
        f'<i>Biochemistry</i> 59, 85–89 (2020)</a> and its <a href="{SI}">Supporting Information</a>.</p>',
        info('INFERRED — the study builds its libraries with the Vazyme VAHTS Universal DNA Library Prep '
             'Kit for Illumina (NP604) following the manufacturer’s guidelines. End preparation, TA '
             'ligation of the indexed Y adapter and P5/P7 PCR are drawn from the Vazyme adapter sheet '
             'for this kit (ND604). The adapter index member and the PCR primer-mix sequences are not '
             'disclosed.'),
        '<h2>From the enriched DNA fraction to the sequenced library</h2>',
        workflow_panel(route),
        '<details><summary>Full enriched preparation: fragmentation, spike-in, controls and size QC</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "enriched_submitted")), '</details>',
        '<details><summary>Independent matched input library</summary>',
        f'<p>The unenriched, no-Fpg control MEF_input_1 has its own HiSeq X Ten run, '
        f'<a href="{INPUT_ARCHIVE.source_url}">{INPUT_ARCHIVE.accession}</a>, which stores '
        '150 bases per mate. It provides the baseline for the enriched-fragment comparison. The '
        'Fpg-treated control follows the same enrichment and library route after Fpg excision.</p>',
        workflow_panel(workflow_from_protocol_graph(graph, "input_submitted")), '</details>',
        SequencingReadout(
            "enriched_submitted",
            caption="INFERRED — VAHTS library with Read 1, Read 2 and i7 index primer contacts",
            note="Each read pair maps both ends of one enriched mouse genomic fragment "
                 "(MEF_enrich_1, SRR10067370).",
            reads=(SourceRead("Read 1", "150 stored", "One end of the copied genomic fragment", "include"),
                   SourceRead("Read 2", "150 stored", "Opposite end of the copied fragment", "include"))),
        '<p class="research-notes"><a href="01_entrap-seq.html">Research notes</a></p></main>',
    ))


def selftest():
    from checks import Check
    from storage import sources_root

    graph = protocol_graph()
    check = Check()
    check("The matched input bypasses affinity capture",
          graph.steps["input_end_prep"].inputs[0].material, "input")
    check("Enriched library prep consumes the recovered eluate",
          graph.steps["enriched_end_prep"].inputs[0].material, "eluate_cleanup_retained")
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
        check("Universal and 96-X adapter strands and index width match the manufacturer sheet",
              (parts[0].top in original and parts[-3].top + "I" * len(parts[-2]) + parts[-1].top in original),
              True)
    else:
        check.skip("Conditional adapter sequence sourcing", "cached manufacturer sheet unavailable")
    check("The reviewed route is publishable", graph.publication_problems(), [])
    check.report()
