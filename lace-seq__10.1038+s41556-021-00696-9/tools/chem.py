"""Private low-input LACE-seq preview of the first-strand cDNA handoff."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from chemdraw import Scene, Segment, workflow_from_protocol_graph, workflow_panel
from illumina import TRUSEQ_READ1
from page import head, info
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SourceItem, StepKind, Terminal
from protocol_model import role

PAGE_FILE = "lace-seq.html"
SOURCE = "Su et al., directly cited Protocol Exchange v1, doi:10.21203/rs.3.pex-1499/v1, Oligos and low-input steps 24–29"
T7_RT_PREFIX = "GATCACTAATACGACTCACTATAGGG"
T7_RT_BODY = T7_RT_PREFIX + TRUSEQ_READ1


def cdna_scene(label):
    sc = Scene()
    sc.strand("cdna", [Segment("T7-RT primer-derived DNA", T7_RT_BODY),
                       role("mouse RNA-derived cDNA")], label=label, mod5="Biotin")
    return sc


def protocol_graph():
    graph = ProtocolGraph("LACE-seq: first-strand cDNA bead handoff", authority=SOURCE,
                          representation="published_instance")
    original = graph.input("ip_template", "First-strand preparation on the original Protein A/G beads",
                           MaterialKind.MOLECULAR, state=cdna_scene("Original IP bead preparation"), primary=True)
    nuclease = graph.input("rnase_h", "RNase H", MaterialKind.CATALYST)
    released = graph.product("released_cdna", "RNase H-treated cDNA in the bead reaction mixture",
                             MaterialKind.MOLECULAR, state=cdna_scene("First strand released from RNA"))
    graph.react("release_cdna", "Release first-strand cDNA by degrading the RNA in the RNA–DNA duplex",
                StepKind.DIGESTION, ((original, InputRole.TEMPLATE), (nuclease, InputRole.CATALYST)), (released,))
    moved = graph.product("moved_supernatant", "Transferred cDNA-containing supernatant", MaterialKind.MOLECULAR,
                          state=released.state)
    ip_remainder = graph.product("original_beads", "Separated Protein A/G beads and residual material",
                                 MaterialKind.MOLECULAR)
    graph.react("transfer", "Magnetically separate the original beads and transfer the supernatant",
                StepKind.CLEANUP, ((released, InputRole.TEMPLATE),), (moved, ip_remainder))
    graph.mark_terminal(Terminal(ip_remainder.id, Disposition.UNRESOLVED,
                                 "Outside the transferred fraction; exact partition is unquantified."))

    beads = graph.input("streptavidin", "Streptavidin beads", MaterialKind.SELECTION)
    captured = graph.product("captured_cdna", "Biotinylated first-strand cDNA retained on streptavidin beads",
                             MaterialKind.MOLECULAR, state=cdna_scene("Streptavidin-retained cDNA"))
    flowthrough = graph.product("capture_supernatant", "Streptavidin capture supernatant", MaterialKind.WASTE)
    graph.react("capture_cdna", "Recover biotinylated cDNA on the second bead type",
                StepKind.AFFINITY_CAPTURE,
                ((moved, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (captured, flowthrough))
    graph.discard(flowthrough, "The cited procedure discards this supernatant.")

    wash = graph.input("wash_buffer", "Source streptavidin-bead wash solutions", MaterialKind.CONDITION)
    retained = graph.product("tailing_input", "Washed bead-bound cDNA for 3′ tailing and pre-PCR",
                             MaterialKind.MOLECULAR, state=captured.state)
    remainder = graph.product("wash_remainder", "Physically separated wash fractions", MaterialKind.WASTE)
    graph.react("wash", "Wash the captured cDNA and retain it on the beads", StepKind.CLEANUP,
                ((captured, InputRole.TEMPLATE), (wash, InputRole.CONDITION)), (retained, remainder))
    graph.discard(remainder, "Outside the retained bead preparation.")
    graph.mark_terminal(Terminal(retained.id, Disposition.UNRESOLVED,
                                 "Selected input to the cited low-input tailing and pre-PCR steps."))
    graph.declare_reviewed_scope(
        ("ip_template", "rnase_h", "release_cdna", "transfer", "streptavidin", "capture_cdna", "wash_buffer", "wash"),
        SOURCE,
    )
    graph.add_source_item(SourceItem("main_methods", "Defining published full Methods and local library geometry",
                                     "Su et al. 2021, doi:10.1038/s41556-021-00696-9"))
    return graph


def render_page():
    graph = protocol_graph()
    return "\n".join([
        head("LACE-seq"), '<main class="wrap"><h1>LACE-seq</h1>',
        '<p><a href="01_lace_seq.html">Research notes</a></p>', info(SOURCE),
        info("Private preview of the low-input mouse RNA library precursor."),
        workflow_panel(workflow_from_protocol_graph(graph, "tailing_input")),
        "</main>",
    ])


def selftest():
    from checks import Check, Source, have
    from storage import sources_root

    graph = protocol_graph()
    check = Check()
    check("Streptavidin receives the transferred Protein A/G supernatant",
          graph.steps["capture_cdna"].inputs[0].material, "moved_supernatant")
    check("The capture supernatant is discarded", graph.terminals["capture_supernatant"].disposition,
          Disposition.DISCARD)
    check("The tailing input remains on streptavidin beads",
          graph.steps["wash"].inputs[0].material, "captured_cdna")
    check("Private preview has no publication marker", "data-protocol-complete=" in render_page(), False)
    source = Source(sources_root() / HERE.parent.name / "source_pdf_e38dad7d0011c07c4fd1.pdf.txt",
                    "https://doi.org/10.21203/rs.3.pex-1499/v1")
    if have(check, source):
        check("T7-RT body and biotin are transcribed from the exact cited revision",
              "/Biotin/" + T7_RT_BODY in source.path.read_text(), True)
    check.report()
