"""Private LAF-Seq preview of the source A primer's first extension."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from chemdraw import Construct, Scene, Segment, feature, revcomp, workflow_from_protocol_graph, workflow_panel
from page import head, info
from pcr import PrimerExtension
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SourceItem, StepKind, Terminal
from protocol_model import role

PAGE_FILE = "laf-seq.html"
SOURCE = "Li, Ko and Li, doi:10.1074/jbc.M115.676296, Table 1, Methods and Fig. 3"
P1 = "CCTCTCTATGGGCAGTCGGTGAT"
A = "CCATCTCATCCCTGCGTGTCTC"
BARCODE_1 = "CTAAGGTAAC"
RC_A1 = "ATCGTTACCTTAGCTGAGTCGGAGACACGCAGGGATGAGATGG"


def strand(construct, *, mod3=""):
    sc = Scene()
    sc.strand("dna", list(construct), label=construct.name, mod3=mod3)
    return sc


def rc_a1_regions():
    barcode = revcomp(BARCODE_1)
    first, after = RC_A1.split(barcode)
    if not after.endswith(revcomp(A)):
        raise ValueError("The RC-A1 body must end in the exact A-primer binding site.")
    return (
        Segment("RC-A1 5′ flank", first),
        Segment("RC-A1 sample barcode 1", barcode, "cbc",
                feature=feature("laf_sample", "sample_index", "fixed")),
        Segment("RC-A1 intervening adapter bases", after[:-len(A)]),
        Segment("RC-A1 A-primer binding site", after[-len(A):]),
    )


def protocol_graph():
    graph = ProtocolGraph("LAF-Seq: first copy of the adapter-ligated DNA", authority=SOURCE,
                          representation="published_instance")
    original = Construct([Segment("5′ adapter P1", P1), role("lesion-adjoining human DNA"), *rc_a1_regions()],
                         name="Recovered P1/RC-A1 single strand")
    template = graph.input("dual_adapter_ssdna", original.name, MaterialKind.MOLECULAR,
                           state=strand(original, mod3="inverted dT"), chemical_state=original,
                           primary=True)
    primer_sequence = Construct([Segment("Adapter A PCR primer", A)], name="Adapter A PCR primer")
    primer = graph.input("primer_a", primer_sequence.name, MaterialKind.OLIGO,
                         state=primer_sequence, source=SOURCE)
    enzyme = graph.input("polymerase", "Herculase II fusion DNA polymerase", MaterialKind.CATALYST)
    extension = PrimerExtension(original, primer_sequence, len(A),
                                "Table 1 places the full A binding site at the RC-A1 end.",
                                template_mod3="inverted dT")
    copied = extension.product("Adapter A-initiated complement")
    product = graph.product("a_primed_copy", "First complement from the original strand in library PCR",
                            MaterialKind.MOLECULAR, state=strand(copied), chemical_state=copied)
    graph.react("first_copy", "Extend primer A from RC-A1 during library PCR", StepKind.EXTENSION,
                ((template, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL), (enzyme, InputRole.CATALYST)),
                (product,), geometry=extension)
    graph.mark_terminal(Terminal(
        product.id, Disposition.UNRESOLVED,
        "Selected first copy within the library PCR. Remaining amplification and Ion PGM acquisition remain open.",
    ))
    graph.declare_reviewed_scope(("dual_adapter_ssdna", "primer_a", "polymerase", "first_copy"), SOURCE)
    graph.add_source_item(SourceItem("library_completion", "Remaining ligation, amplification and acquisition geometry",
                                     "Defining Methods, Table 1 and applicable Ion Torrent PGM original documentation"))
    return graph


def render_page():
    graph = protocol_graph()
    return "\n".join([
        head("LAF-Seq"), '<main class="wrap"><h1>LAF-Seq</h1>',
        '<p><a href="01_laf-seq.html">Research notes</a></p>', info(SOURCE),
        info("Private DNA library preview after recovery of the adapter-ligated single strand. The human insert is symbolic."),
        workflow_panel(workflow_from_protocol_graph(graph, "a_primed_copy")),
        "</main>",
    ])


def selftest():
    from checks import Check, Source, have
    from storage import sources_root

    graph = protocol_graph()
    check = Check()
    check("The adapter A primer lands on the original RC-A1-bearing strand",
          graph.steps["first_copy"].inputs[0].material, "dual_adapter_ssdna")
    check("The first copy ends with the copied P1 arm",
          graph.materials["a_primed_copy"].chemical_state.top().endswith(revcomp(P1)), True)
    check("The first copy is an unresolved PCR intermediate", graph.terminals["a_primed_copy"].disposition,
          Disposition.UNRESOLVED)
    check("Private preview has no publication marker", "data-protocol-complete=" in render_page(), False)
    src = Source(sources_root() / HERE.parent.name / "PMC4645595.html.txt",
                 "https://pmc.ncbi.nlm.nih.gov/articles/PMC4645595/")
    if have(check, src):
        main = src.path.read_text()
        check("All selected adapter orderings match published Table 1",
              all(oligo in main for oligo in (P1, A, "Phosphate-" + RC_A1 + "-inverted T")), True)
    check.report()
