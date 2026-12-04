"""Private workflow for the final Nested Patch PCR and library pooling."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Scene, Segment, feature, workflow_from_protocol_graph, workflow_panel
from pcr import PCRGeometry
from protocol_graph import (
    Disposition, InputRole as R, MaterialKind as K, ProtocolGraph, SequencingPlan,
    SourceItem, StepKind as S, Terminal,
)

PAGE_FILE = "nested-patch-pcr.html"
SOURCE = "Varley and Mitra, Genome Research 18:1844–1850, Figure 2 and Methods"


def tailed_primer(sample, side):
    scene = Scene()
    index = feature(f"nested_patch.{sample}.{side.lower()}", "sample_index", "unknown",
                    note="Six bases identify the sample from this end.")
    scene.strand("Primer", [
        Segment("454 sequencing tail", f"[454 {side}]", placeholder=True),
        Segment("Sample index", "NNNNNN", placeholder=True, feature=index),
        Segment("Universal priming arm", "[universal arm]", placeholder=True),
    ])
    return scene


def cleanup(graph, template, key):
    column = graph.input(key + "_column", "QIAquick spin column", K.CONDITION)
    elution = graph.product(key + "_eluate", "Recovered DNA in column eluate", K.MOLECULAR)
    excluded = graph.product(key + "_excluded", "Excluded column fractions", K.WASTE)
    graph.react(key, "Purify DNA on a QIAquick spin column", S.CLEANUP,
                ((template, R.TEMPLATE), (column, R.CONDITION)), (elution, excluded))
    graph.discard(excluded, "Excluded during column purification.")
    return elution


def sample_library(graph, sample):
    selected = graph.input(sample + "_selected",
                           f"{sample.title()} exonuclease-treated patch-selection mixture",
                           K.MOLECULAR, primary=True)
    purified = cleanup(graph, selected, sample + "_selection_cleanup")
    template = Scene()
    template.strand("Selected DNA", [
        Segment("Patch-selected amplicon", "[amplicon with ligated universal handles]",
                placeholder=True),
    ])
    primers = tuple(graph.input(sample + "_" + side.lower(), f"Sample-specific 454 {side}-tailed primer",
                                K.OLIGO, state=tailed_primer(sample, side))
                    for side in ("A", "B"))
    polymerase = graph.input(sample + "_polymerase", "Platinum Taq", K.CATALYST)
    amplified = graph.product(sample + "_amplified", "Sample-indexed amplicon preparation",
                              K.MOLECULAR)
    graph.react(sample + "_pcr", "Amplify with sample-specific 454-tailed universal primers",
                S.PCR, ((purified, R.TEMPLATE), (polymerase, R.CATALYST),
                        *((primer, R.STRUCTURAL) for primer in primers)), (amplified,),
                geometry=PCRGeometry.unavailable(
                    template,
                    reason="The article gives the primer architecture. Exact primer and template "
                           "sequences depend on Supplemental Material 1."))
    gel = graph.product(sample + "_gel", "PCR product aliquot checked on agarose", K.QC)
    production = graph.product(sample + "_production", "PCR stock for cleanup", K.MOLECULAR)
    graph.react(sample + "_qc", "Check an aliquot of the PCR smear by agarose gel",
                S.SPLIT, ((amplified, R.TEMPLATE),), (gel, production))
    graph.mark_terminal(Terminal(gel.id, Disposition.QC, "Agarose gel check."))
    return cleanup(graph, production, sample + "_product_cleanup")


def protocol_graph():
    graph = ProtocolGraph("Nested Patch PCR final library preparation", authority=SOURCE,
                          representation="published_instance")
    normal = sample_library(graph, "normal")
    tumor = sample_library(graph, "tumor")
    library = graph.product("library", "Pooled barcoded products for 454 FLX",
                            K.LIBRARY)
    graph.react("pool", "Quantify and pool equal DNA quantities from the two cleaned samples",
                S.POOL, ((normal, R.TEMPLATE), (tumor, R.TEMPLATE)), (library,))
    graph.sequence(library, SequencingPlan(
        limitation="Figure 2 places the sample barcode at the beginning of each read. "
                   "Exact loading and run parameters remain open."))
    graph.add_source_item(SourceItem(
        "supplement", "Original Supplemental Material 1 oligo list remains open",
        "Exact selected ends, universal primer contacts, barcode values and 454 loading "
        "cannot be checked from the inspected main article."))
    return graph


def render_page():
    from page import head, info

    title = "Nested Patch PCR"
    graph = protocol_graph()
    return "\n".join((
        head(title),
        '<main class="wrap"><h1>Nested Patch PCR</h1>',
        '<p><a href="01_nested-patch-pcr.html">Research notes</a></p>',
        info("Private preview of the final universal PCR and pooling. Exact oligos and "
             "primer placement require the original supplement."),
        workflow_panel(workflow_from_protocol_graph(graph, "normal_product_cleanup_eluate")),
        workflow_panel(workflow_from_protocol_graph(graph, "tumor_product_cleanup_eluate")),
        '<p>The two cleaned products are quantified and pooled in equal quantities for 454 FLX.</p>',
        '</main></body></html>',
    ))


def selftest():
    from checks import Check

    checks = Check()
    graph = protocol_graph()
    checks("Independent sample preparations enter the pool after cleanup",
           tuple(port.material for port in graph.steps["pool"].inputs),
           ("normal_product_cleanup_eluate", "tumor_product_cleanup_eluate"))
    checks.report()


if __name__ == "__main__":
    selftest()
