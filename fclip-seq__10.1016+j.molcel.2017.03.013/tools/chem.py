"""Private fCLIP-seq model of gel recovery and the RNA-to-cDNA handoff."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Scene, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SourceItem, StepKind, Terminal
from protocol_model import molecule, role

PAGE_FILE = "fclip-seq.html"
SOURCE = "Kim, Jeong and Kim, doi:10.1016/j.molcel.2017.03.013; reported procedure for GEO GSM2459873"


def protocol_graph():
    graph = ProtocolGraph("fCLIP-seq HEK293T RNA-to-cDNA handoff",
                          authority=SOURCE, representation="published_instance")
    input_rna = graph.input(
        "three_prime_mix", "3′-adapter ligation reaction products", MaterialKind.MOLECULAR,
        state=molecule("Ligation mixture", (role("3′-adapter-bearing endogenous RNA"), role("free adapter"))),
        primary=True,
    )
    gel = graph.input("urea_page", "Denaturing urea-PAGE selection", MaterialKind.SELECTION)
    recovered = graph.product("three_prime_eluate", "Recovered 3′-adapter-bearing RNA", MaterialKind.MOLECULAR,
                              state=molecule("First ligation product", (role("3′-adapter-bearing RNA"),)))
    other = graph.product("nonselected_gel", "Separated nonselected gel fractions", MaterialKind.WASTE)
    graph.react("recover_three_prime", "Recover the 3′-ligated RNA from the excised gel", StepKind.SELECTION,
                ((input_rna, InputRole.TEMPLATE), (gel, InputRole.SELECTION)), (recovered, other))
    graph.discard(other, "Outside the excised fraction; free-adapter carryover is unquantified.")

    adapter = graph.input("five_prime_adapter", "Study 5′ adapter", MaterialKind.ADAPTER)
    ligase = graph.input("ligase", "T4 RNA ligase 1", MaterialKind.CATALYST)
    ends = Scene()
    substrate_end = role("5′ end of the recovered RNA")
    adapter_end = role("3′ end of the 5′ adapter")
    ends.strand("substrate", [substrate_end], label="3′-adapter-bearing RNA")
    ends.strand("adapter", [adapter_end], label="Incoming 5′ adapter")
    ends.ligation_end("substrate", substrate_end.name, kind="single-strand", polarity="5-prime", owner="substrate")
    ends.ligation_end("adapter", adapter_end.name, kind="single-strand", polarity="3-prime", owner="adapter")
    geometry = AdapterLigationGeometry.known(
        "single-strand", ends, statement="Show only the polarity of the compatible ends. Oligo bodies and modifications remain open.")
    tagged = graph.product("dual_adapter_rna", "RNA reported with both adapters attached", MaterialKind.MOLECULAR,
                           state=molecule("Second ligation product", (role("RNA bearing the 5′ and 3′ adapters"),)))
    graph.react("attach_five_prime", "Attach the 5′ adapter to the recovered RNA", StepKind.LIGATION,
                ((recovered, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST)),
                (tagged,), geometry=geometry)

    primer = graph.input("rt_primer", "Study reverse-transcription primer", MaterialKind.OLIGO)
    rt = graph.input("reverse_transcriptase", "SuperScript III", MaterialKind.CATALYST)
    cdna = graph.product("cdna", "First-strand cDNA from the doubly adapted RNA", MaterialKind.MOLECULAR,
                         state=molecule("First-strand preparation", (role("cDNA for library PCR"),)))
    graph.react("reverse_transcribe", "Reverse-transcribe the RNA after both adapter attachments",
                StepKind.REVERSE_TRANSCRIPTION,
                ((tagged, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)),
                (cdna,))
    graph.mark_terminal(Terminal(cdna.id, Disposition.UNRESOLVED,
                                 "Source input to Phusion PCR. Exact primer and resulting library geometry remain open."))
    graph.declare_reviewed_scope(
        ("three_prime_mix", "urea_page", "recover_three_prime", "five_prime_adapter", "ligase", "attach_five_prime",
         "rt_primer", "reverse_transcriptase", "reverse_transcribe"),
        SOURCE,
    )
    graph.add_source_item(SourceItem("defining_methods", "Complete oligo and library layout",
                                     "Defining publication Methods and actual chemistry supplements"))
    return graph


def render_page():
    graph = protocol_graph()
    return "\n".join([
        head("fCLIP-seq"), '<main class="wrap"><h1>fCLIP-seq</h1>',
        '<p><a href="01_fclip-seq.html">Research notes</a></p>', info(SOURCE),
        info("Private preview of HEK293T fCLIP-seq using the matched sample preparation record."),
        workflow_panel(workflow_from_protocol_graph(graph, "cdna")),
        "</main>",
    ])


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("5′ ligation consumes the gel-recovered 3′ ligation product",
          graph.steps["attach_five_prime"].inputs[0].material, "three_prime_eluate")
    check("Reverse transcription consumes the dual-adapter RNA",
          graph.steps["reverse_transcribe"].inputs[0].material, "dual_adapter_rna")
    check("cDNA remains the unresolved PCR precursor", graph.terminals["cdna"].disposition, Disposition.UNRESOLVED)
    check("Private preview has no publication marker", "data-protocol-complete=" in render_page(), False)
    check.report()
