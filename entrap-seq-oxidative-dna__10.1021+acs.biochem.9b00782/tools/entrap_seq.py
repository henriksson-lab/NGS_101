"""Private enTRAP-seq workflow for the published mouse DNA preparation."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Scene, Segment, complement_segments, workflow_from_protocol_graph, workflow_panel
from protocol_graph import Disposition, InputRole as R, MaterialKind as K, ProtocolGraph
from protocol_graph import SequencingPlan, SourceItem, StepKind as S, Terminal
from protocol_model import role

PAGE_FILE = "entrap-seq.html"
SI = "https://doi.org/10.1021/acs.biochem.9b00782.s001"
SOURCE = "Fang and Zou, published Supporting Information, pp. S2–S3 and Table S2"


def selected_spike_window():
    parts = (
        Segment("Spike-in 5′ interval", "TGTTCATCATGGGTC"),
        Segment("8-oxoG", "G", note="Physical 8-oxoguanine at the printed /OG/ position."),
        Segment("Spike-in 3′ interval", "TCGGTATATCAGCT"),
    )
    return Scene.duplex(parts, bottom=complement_segments(parts), label="Local OG sequence 1 spike-in window")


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
                              state=role("Genomic fragments"))
    graph.react("fragment", "Fragment extracted genomic DNA", S.FRAGMENTATION,
                ((gdna, R.TEMPLATE), (nuclease, R.CATALYST)), (fragments,))
    cleaned = recover(graph, "fragment_cleanup", fragments, "CMPure fragment cleanup")
    spike = graph.input("spike", "Source model spike-in mixture", K.MOLECULAR,
                        state=selected_spike_window())
    mixture = graph.product("spiked", "Genomic fragments with separately added model DNA",
                            K.MOLECULAR, state=spike.state)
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
    bound = graph.product("bound", "Bead-associated complexes", K.MOLECULAR, state=complexes.state)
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
        kit = graph.input(key + "_kit", "Vazyme NP604 DNA library kit", K.MOLECULAR)
        amplified = graph.product(key + "_amplified", "Amplified library material", K.MOLECULAR)
        graph.react(key + "_library_prep", "Construct and amplify the NP604 library",
                    S.MAGIC, ((sample, R.TEMPLATE), (kit, R.STRUCTURAL)), (amplified,),
                    reason="The study delegates library preparation to NP604. The study revision "
                           "and intermediate geometry remain open.")
        first = graph.input(key + "_size_first_beads", "0.55× VAHTS N411 beads", K.SELECTION)
        supernatant = graph.product(key + "_size_supernatant", "First-cut supernatant",
                                     K.MOLECULAR, inferred=True)
        large = graph.product(key + "_large_fraction", "First-cut bead-bound fraction", K.WASTE)
        graph.react(key + "_size_first", "INFERRED — retain supernatant after the first size cut",
                    S.CLEANUP, ((amplified, R.TEMPLATE), (first, R.SELECTION)),
                    (supernatant, large), source=SOURCE)
        graph.discard(large, "Outside the selected double-sided bead fraction.")
        second = graph.input(key + "_size_second_beads", "Additional 0.2× VAHTS N411 beads",
                             K.SELECTION)
        selected = graph.product(key + "_size_selected", "Recovered 300–500 bp library",
                                 K.MOLECULAR, inferred=True)
        small = graph.product(key + "_small_fraction", "Second-cut supernatant", K.WASTE)
        graph.react(key + "_size_selection", "INFERRED — recover the second bead-bound fraction",
                    S.CLEANUP, ((supernatant, R.TEMPLATE), (second, R.SELECTION)),
                    (selected, small), source=SOURCE)
        graph.discard(small, "Outside the selected double-sided bead fraction.")
        library = graph.product(key + "_library", "Retained production library", K.LIBRARY)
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
        graph.sequence(submitted, SequencingPlan(
            limitation="The Supporting Information names HiSeq X Ten. Exact oligos, "
                       "read lengths and index acquisition remain open."))
    graph.add_source_item(SourceItem(
        "library_method", "Study-era NP604 library preparation",
        "Exact adapter, primer and acquisition geometry remains open."))
    return graph


def render_page():
    from page import head, info

    graph = protocol_graph()
    title = "enTRAP-seq"
    return "\n".join((
        head(title), '<main class="wrap"><h1>' + title + '</h1>',
        '<p><a href="01_entrap-seq.html">Research notes</a></p>',
        info("Private preview of mouse genomic affinity enrichment. The fixed DNA window "
             "belongs to the stated synthetic spike-in. Native genomic sites are unassigned."),
        workflow_panel(workflow_from_protocol_graph(graph, "enriched_submitted")),
        "<h2>Matched input library</h2>",
        workflow_panel(workflow_from_protocol_graph(graph, "input_submitted")), "</main>",
    ))


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("The matched input bypasses affinity capture",
          graph.steps["input_library_prep"].inputs[0].material, "input")
    check("Enriched library prep consumes the recovered eluate",
          graph.steps["enriched_library_prep"].inputs[0].material, "eluate_cleanup_retained")
    check("The source remains private", graph.publishable, False)
    check.report()
