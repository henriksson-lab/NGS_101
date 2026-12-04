"""Private Methyl-seq digest and reported library preparation."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Scene, Segment, workflow_from_protocol_graph, workflow_panel
from page import head, info
from pcr import PCRGeometry
from protocol_graph import (
    InputRole as R, MaterialKind as K, ProtocolGraph, SequencingPlan, SourceItem,
    StepKind as S,
)

PAGE_FILE = "methyl-seq.html"
SOURCE = "Brunner et al. doi:10.1101/gr.088773.108, Methyl-seq and meDIPSeq library construction"


def digest_fragment():
    scene = Scene()
    top = Segment("Genomic duplex interval", "N" * 24, placeholder=True)
    bottom = Segment("Opposite genomic interval", "n" * 24, placeholder=True)
    tail = Segment("Restriction-derived 5′ overhang", "CG", inferred=True)
    scene.strand("Top", [tail, top], mod5="p")
    scene.anneal("Bottom", [tail, bottom], to="Top", pair=(bottom.name, top.name), mod5="p")
    for strand in ("Top", "Bottom"):
        scene.overhang(strand, tail.name, polarity="5-prime", owner="substrate")
    return scene


def amplify(graph, template, key, label, kind):
    forward = graph.input(key + "_fwd", "Forward PCR primer", K.OLIGO)
    reverse = graph.input(key + "_rev", "Reverse PCR primer", K.OLIGO)
    polymerase = graph.input(key + "_enzyme", "PCR polymerase", K.CATALYST)
    result = graph.product(key + "_product", label, kind)
    state = Scene()
    state.strand("Template", [Segment("Adapter-bearing DNA", "[adapter-bearing template]",
                                     placeholder=True)])
    graph.react(key, label, S.PCR,
                ((template, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                 (polymerase, R.CATALYST)), (result,),
                geometry=PCRGeometry.unavailable(
                    state, reason="Actual primer identities and contacts require Supplemental Protocol 1."))
    return result


def protocol_graph(enzyme="HpaII"):
    if enzyme not in ("HpaII", "MspI"):
        raise ValueError("Select one of the source restriction digests.")
    graph = ProtocolGraph("Methyl-seq " + enzyme, authority=SOURCE,
                          representation="published_instance")
    dna = graph.input("dna", "Selected genomic DNA preparation", K.MOLECULAR, primary=True)
    nuclease = graph.input("enzyme", enzyme, K.CATALYST)
    digest = graph.product("digest", "Restriction products and reaction companions", K.MOLECULAR,
                           state=digest_fragment(), inferred=True)
    graph.react("digest_dna", f"INFERRED — representative {enzyme} fragment with two 5′ CG ends",
                S.DIGESTION, ((dna, R.TEMPLATE), (nuclease, R.CATALYST)), (digest,))
    adapter = graph.input("adapter", "Historical Illumina Library Construction Kit adapters",
                          K.ADAPTER)
    ligase = graph.input("ligase", "Library adaptor ligase", K.CATALYST)
    ligated = graph.product("ligated", "Adaptor-bearing fragment preparation", K.MOLECULAR)
    graph.react("ligation", "Ligate library adapters", S.LIGATION,
                ((digest, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST)), (ligated,),
                geometry=AdapterLigationGeometry.unavailable(
                    "The reference shows the restriction digest ends. The precise preligation "
                    "end processing and adaptor contacts require the study supplement.", digest.state))
    first = amplify(graph, ligated, "initial_pcr", "Amplify adaptor-bearing DNA", K.MOLECULAR)
    gel = graph.input("gel", "Gel extraction of 100–350 bp products", K.CONDITION)
    kept = graph.product("selected", "Gel-recovered adaptor-bearing DNA", K.MOLECULAR)
    rejected = graph.product("rejected", "Excluded gel material", K.WASTE)
    graph.react("select_gel", "Recover adapter-bearing products by gel extraction", S.CLEANUP,
                ((first, R.TEMPLATE), (gel, R.CONDITION)), (kept, rejected))
    graph.discard(rejected, "Excluded by physical gel selection.")
    library = amplify(graph, kept, "second_pcr", "Amplify the recovered gel fraction", K.LIBRARY)
    graph.sequence(library, SequencingPlan(
        limitation="Illumina 1G Genome Analyzer. Actual sequencing-primer geometry and run "
                   "cycles are unresolved. The 25-nt alignment setting is computational."))
    graph.add_source_item(SourceItem(
        "supplement", "Original Supplemental Protocol 1 and historical Illumina kit",
        "Exact preligation end processing, PCR contacts and read acquisition remain open."))
    return graph


def render_page():
    graph = protocol_graph()
    return "\n".join((
        head("Methyl-seq"), '<main class="wrap"><h1>Methyl-seq</h1>',
        '<p><a href="01_methyl_seq.html">Research notes</a></p>',
        info("Private preview of the HpaII branch. INFERRED — the displayed genomic ends "
             "follow the enzyme cleavage register. MspI is a separate digest."),
        workflow_panel(workflow_from_protocol_graph(graph, "second_pcr_product")),
        '</main></body></html>',
    ))


def selftest():
    from checks import Check

    checks = Check()
    for enzyme in ("HpaII", "MspI"):
        graph = protocol_graph(enzyme)
        checks(f"{enzyme} second PCR takes the physically selected gel fraction",
               graph.steps["second_pcr"].inputs[0].material, "selected")
    checks.report()
