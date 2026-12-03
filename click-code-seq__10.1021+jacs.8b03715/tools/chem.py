"""Private Click-code-seq preview of the yeast indexing-to-Q5 handoff."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from chemdraw import Construct, Segment, feature, revcomp, workflow_from_protocol_graph, workflow_panel
import illumina as il
from page import head, info
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import Disposition, InputRole, MaterialKind, MolecularRelation, ProtocolGraph, SourceItem, StepKind, Terminal
from protocol_model import role

PAGE_FILE = "click-code-seq.html"
SOURCE = "Wu, McKeague and Sturla, doi:10.1021/jacs.8b03715, Supporting Information, yeast genomic DNA methods and Table S1"
P5_SECOND = il.P5[:19]
P7_SECOND = il.P7[:19]


def protocol_graph():
    graph = ProtocolGraph("Click-code-seq: indexed yeast library amplification",
                          authority=SOURCE, representation="published_instance")
    indexed = Construct([
        Segment("P5-uni outer arm", il.TRUSEQ_P5_FULL, inferred=True),
        Segment("P5-uni adapter-proximal bases", "GCCGTCGAC", inferred=True),
        role("yeast insert and lesion-code interior"),
        Segment("P7 indexed primer inner arm", revcomp(il.TRUSEQ_READ2), inferred=True),
        Segment("P7 index", "N" * 6, "cbc", placeholder=True,
                feature=feature("click_sample", "sample_index", "fixed")),
        Segment("P7 indexed primer outer arm", revcomp(il.P7), inferred=True),
    ], name="Selected indexed yeast library family")
    raw = graph.input("indexed_pcr", "Index PCR product before SPRIselect", MaterialKind.MOLECULAR,
                      state=indexed, primary=True, inferred=True, source=SOURCE)
    beads = graph.input("spriselect", "SPRIselect beads", MaterialKind.CONDITION, source=SOURCE)
    purified = graph.product("purified_indexed", "Purified indexing PCR product", MaterialKind.MOLECULAR,
                             state=indexed, inferred=True)
    waste = graph.product("cleanup_waste", "Discarded cleanup fractions", MaterialKind.WASTE)
    graph.react("index_cleanup", "INFERRED — purify the indexing PCR product", StepKind.CLEANUP,
                ((raw, InputRole.TEMPLATE), (beads, InputRole.CONDITION)), (purified, waste))
    graph.discard(waste, "The selected PCR uses the cleaned library eluate.")
    p5 = graph.input("p5_second", "Pr-P5-2nd", MaterialKind.OLIGO,
                     state=Construct([Segment("Pr-P5-2nd", P5_SECOND)]), source=SOURCE)
    p7 = graph.input("p7_second", "Pr-P7-2nd", MaterialKind.OLIGO,
                     state=Construct([Segment("Pr-P7-2nd", P7_SECOND)]), source=SOURCE)
    enzyme = graph.input("q5", "Q5 polymerase", MaterialKind.CATALYST, source=SOURCE)
    product = graph.product("amplified", "Amplified indexed yeast library family", MaterialKind.MOLECULAR,
                            state=indexed, inferred=True)
    geometry = PCRGeometry.exact(indexed,
                                 PCRPrimer("Pr-P5-2nd", P5_SECOND, anneal_nt=len(P5_SECOND)),
                                 PCRPrimer("Pr-P7-2nd", P7_SECOND, anneal_nt=len(P7_SECOND)),
                                 statement="Table S1 places both short second primers at the outer ends of the indexing primers.")
    graph.react("second_pcr", "INFERRED — amplify the indexed duplex with the short Table S1 primers", StepKind.PCR,
                ((purified, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                 (p7, InputRole.STRUCTURAL), (enzyme, InputRole.CATALYST)), (product,),
                geometry=geometry, relations=(MolecularRelation.PCR_PRODUCT,))
    graph.mark_terminal(Terminal(product.id, Disposition.UNRESOLVED,
                                 "Private selected endpoint before the final SPRIselect cleanup and MiSeq acquisition."))
    graph.declare_reviewed_scope(("indexed_pcr", "spriselect", "index_cleanup", "p5_second", "p7_second",
                                  "q5", "second_pcr"), SOURCE)
    graph.add_source_item(SourceItem("library_completion", "Earlier indexing geometry and final acquisition",
                                     "Supporting Information yeast genomic Methods, Figure S7, Table S1 and study run metadata"))
    return graph


def render_page():
    graph = protocol_graph()
    return "\n".join([
        head("Click-code-seq"), '<main class="wrap"><h1>Click-code-seq</h1>',
        '<p><a href="01_click-code-seq.html">Research notes</a></p>', info(SOURCE),
        info("Private yeast library preview. Indexed-duplex termini are inferred from the printed indexing primers. The insert and sample index are symbolic."),
        workflow_panel(workflow_from_protocol_graph(graph, "amplified")),
        "</main>",
    ])


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("Q5 library PCR consumes the purified indexing product", graph.steps["second_pcr"].inputs[0].material,
          "purified_indexed")
    check("Bounded route ends before final library cleanup", graph.terminals["amplified"].disposition,
          Disposition.UNRESOLVED)
    check("Private preview has no publication marker", "data-protocol-complete=" in render_page(), False)
    check.report()
