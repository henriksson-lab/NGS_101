"""Private 2015 NAD-captureSeq reconstruction through the AdaptorA RT contact."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Scene, Segment, revcomp, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import (AnnotationSlot, DetailView, Disposition, InputRole, MaterialKind,
                            ProtocolGraph, SourceItem, StepKind, Terminal)
from protocol_views import render_annotations

TITLE = "NAD captureSeq — selected 2015 AdaptorA route"
PAGE_FILE = "nad-captureseq.html"
FIGURE = ("Cahová et al. (2015), published Figure 1, "
          "10.1038/nature14020, publisher slide MOESM17.")
OLIGO_TABLE = "Cahová et al. (2015), published Supplementary Table 1, p. 1."
ADAPTER = "CTGTAGGCACCATCAAT"
RT_PRIMER = "ATTGATGGTGCCTACAG"


def adapter_state():
    scene = Scene()
    scene.strand("AdaptorA", [Segment("AdaptorA DNA", ADAPTER)],
                 mod5="App", mod3="C3 spacer")
    return scene


def ligation_input():
    scene = adapter_state()
    scene.strand("RNA", [Segment("Captured RNA", "XXXXXX", placeholder=True)],
                 mod3="OH", label="Selected ligation-competent RNA end")
    scene.ligation_end("RNA", "Captured RNA", kind="single-strand", polarity="3-prime",
                       owner="substrate")
    scene.ligation_end("AdaptorA", "AdaptorA DNA", kind="single-strand", polarity="5-prime")
    return scene


def adapted_rna():
    scene = Scene()
    scene.strand("RNA–AdaptorA", [
        Segment("Captured RNA", "XXXXXX", placeholder=True, inferred=True),
        Segment("AdaptorA DNA", ADAPTER, inferred=True),
    ], mod3="C3 spacer", label="INFERRED selected captured RNA and ligated DNA adaptor")
    scene.junction("RNA–AdaptorA", "Captured RNA", "AdaptorA DNA")
    return scene


def rt_contact():
    scene = adapted_rna()
    scene.anneal("RTprimerA", [Segment("RTprimerA", RT_PRIMER)],
                 to="RNA–AdaptorA", pair=("RTprimerA", "AdaptorA DNA"))
    scene.mark("RTprimerA", "RTprimerA", "Primer 3′ end faces the RNA segment")
    return scene


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=FIGURE + " " + OLIGO_TABLE,
                      representation="published_instance")
    captured = g.input("captured", "Bead-associated RNA after the published NAD capture",
                       MaterialKind.MOLECULAR, primary=True, source=FIGURE)
    adaptor = g.input("adaptor", "Published preadenylated and C3-blocked AdaptorA",
                      MaterialKind.ADAPTER, state=adapter_state(), source=OLIGO_TABLE)
    ligase = g.input("ligase", "RNA end ligation activity; historical enzyme and settings open",
                      MaterialKind.CATALYST, source=FIGURE)
    ligated = g.product("ligated", "Selected bead-associated RNA with its first adaptor",
                        MaterialKind.MOLECULAR, state=adapted_rna(), inferred=True)
    g.react("attach_adaptor", "INFERRED — attach AdaptorA to the selected RNA 3′ end",
            StepKind.LIGATION,
            ((captured, InputRole.TEMPLATE), (adaptor, InputRole.STRUCTURAL),
             (ligase, InputRole.CATALYST)), (ligated,),
            geometry=AdapterLigationGeometry.known(
                "single-strand", ligation_input(),
                statement="Figure 1 places the first adaptor opposite the bead-bound cap. "
                          "Table 1 supplies the activated 5′ end and blocked distal end."),
            source=FIGURE + " " + OLIGO_TABLE)
    primer_view = Scene()
    primer_view.strand("RTprimerA", [Segment("RTprimerA", RT_PRIMER)])
    primer = g.input("rt_primer", "Published RTprimerA", MaterialKind.OLIGO,
                     state=primer_view, source=OLIGO_TABLE)
    enzyme = g.input("rt_enzyme", "Reverse transcriptase; historical variant and settings open",
                     MaterialKind.CATALYST, source=FIGURE)
    first_strand = Scene()
    first_strand.strand("first cDNA", [
        Segment("RTprimerA retained at cDNA 5′", RT_PRIMER, inferred=True),
        Segment("Copied RNA interval", "XXXXXX", placeholder=True, inferred=True),
    ], label="INFERRED selected first cDNA with unknown extension extent")
    cdna = g.product("cdna", "First cDNA before the Figure 1 tailing step",
                     MaterialKind.MOLECULAR, state=first_strand, inferred=True)
    g.react("reverse_transcribe", "INFERRED — extend the annealed primer into the RNA",
            StepKind.REVERSE_TRANSCRIPTION,
            ((ligated, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL),
             (enzyme, InputRole.CATALYST)), (cdna,),
            source=FIGURE)
    g.annotate(DetailView("reverse_transcribe", "INFERRED — RTprimerA contact on the first adaptor",
                          "The whole primer pairs to AdaptorA with its 3′ end facing the RNA.",
                          state=rt_contact()))
    g.mark_terminal(Terminal(cdna.id, Disposition.UNRESOLVED,
                             "Local first-cDNA model. Full native library and read geometry remain open."))
    g.declare_reviewed_scope(("captured", "adaptor", "ligase", "attach_adaptor", "rt_primer",
                              "rt_enzyme", "reverse_transcribe"), FIGURE + " " + OLIGO_TABLE)
    g.add_source_item(SourceItem("defining_methods", "Complete 2015 preparation and sequencing methods",
                                 "10.1038/nature14020; source unavailable in checked routes."))
    return g


def render_page():
    graph = protocol_graph()
    return "\n".join((
        head(TITLE), '<main class="wrap"><h1>' + TITLE + '</h1>',
        info("Private view. The inferred molecular interfaces combine the published Figure 1 "
             "orientation with the AdaptorA and RTprimerA orders in Supplementary Table 1. "
             "Capture settings, cDNA tailing and the later library steps remain open."),
        workflow_panel(workflow_from_protocol_graph(graph, "cdna")),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '<p><a href="01_nad-captureseq.html">Research notes</a></p></main>',
    ))


def selftest():
    from checks import Check, Source, have
    from storage import sources_root

    check = Check()
    graph = protocol_graph()
    check("AdaptorA and RTprimerA are complete complements", revcomp(ADAPTER), RT_PRIMER)
    check("First cDNA uses the ligation product and named primer",
          tuple(port.material for port in graph.steps["reverse_transcribe"].inputs[:2]),
          ("ligated", "rt_primer"))
    check("Publication remains blocked at the missing sequencing terminal",
          "no terminal output is designated for sequencing" in graph.publication_problems(), True)
    source = Source(sources_root() / Path(__file__).resolve().parents[1].name /
                    "nature14020_41586_2015_BFnature14020_MOESM24_ESM.pdf.txt",
                    OLIGO_TABLE)
    if have(check, source, label="Published selected oligo orders"):
        text = source.path.read_text()
        check("First adaptor bases and terminal modifications match Table 1",
              f"rAp-5′-5′-p{ADAPTER}-spacer C3" in text, True)
        check("Full RTprimerA order matches Table 1", f"5′ {RT_PRIMER} 3′" in text, True)
    check.report()
