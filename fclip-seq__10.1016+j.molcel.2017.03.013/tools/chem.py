"""Private fCLIP-seq model of gel recovery and the RNA-to-cDNA handoff."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Scene, workflow_from_protocol_graph, workflow_panel
from page import head, info
from pcr import PCRGeometry
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceItem, StepKind
from protocol_model import molecule, role

PAGE_FILE = "fclip-seq.html"
SOURCE = "Kim, Jeong and Kim, doi:10.1016/j.molcel.2017.03.013; reported procedure for GEO GSM2459873"


def protocol_graph():
    graph = ProtocolGraph("fCLIP-seq HEK293T RNA-to-cDNA handoff",
                          authority=SOURCE, representation="published_instance")
    input_rna = graph.input(
        "size_selected_rna", "End-treated RNA recovered in the 25–160 nt urea-PAGE fraction",
        MaterialKind.MOLECULAR, primary=True,
        state=molecule("Selected input RNA", (role("25–160 nt RNA population"),)),
    )
    adapter3 = graph.input("three_prime_adapter", "Study 3′ adapter", MaterialKind.ADAPTER)
    ligase3 = graph.input("truncated_kq", "NEB T4 RNA ligase 2 truncated KQ",
                          MaterialKind.CATALYST)
    ends3 = Scene()
    acceptor = role("RNA acceptor end")
    donor = role("3′ adapter donor end")
    ends3.strand("rna", [acceptor], mod3="OH", label="Compatible RNA acceptor")
    ends3.strand("adapter", [donor], mod5="App", label="Compatible preadenylated donor")
    ends3.ligation_end("rna", acceptor.name, kind="single-strand", polarity="3-prime",
                       owner="substrate")
    ends3.ligation_end("adapter", donor.name, kind="single-strand", polarity="5-prime",
                       owner="adapter")
    mixture = Scene()
    mixture.strand("ligated RNA", [role("RNA"), role("attached 3′ adapter")])
    mixture.junction("ligated RNA", "RNA", "attached 3′ adapter", "3′ adapter ligation")
    mixture.strand("free adapter", [role("unreacted 3′ adapter")])
    ligated = graph.product("three_prime_mix", "3′ adapter ligation products",
                            MaterialKind.MOLECULAR, state=mixture)
    graph.react("attach_three_prime", "INFERRED — donor and acceptor ends for reported 3′ adapter ligation",
                StepKind.LIGATION,
                ((input_rna, InputRole.TEMPLATE), (adapter3, InputRole.STRUCTURAL),
                 (ligase3, InputRole.CATALYST)), (ligated,),
                geometry=AdapterLigationGeometry.known(
                    "single-strand", ends3, statement="NEB M0373 identifies 5′ preadenylated "
                    "donor and RNA 3′ hydroxyl requirements. Exact oligo order and "
                    "heterogeneity of the input RNA remain open."))
    gel = graph.input("urea_page", "Denaturing urea-PAGE selection", MaterialKind.SELECTION)
    recovered = graph.product("three_prime_eluate", "Recovered 3′-adapter-bearing RNA", MaterialKind.MOLECULAR,
                              state=molecule("First ligation product", (role("3′-adapter-bearing RNA"),)))
    other = graph.product("nonselected_gel", "Separated nonselected gel fractions", MaterialKind.WASTE)
    graph.react("recover_three_prime", "Recover the 3′-ligated RNA from the excised gel", StepKind.SELECTION,
                ((ligated, InputRole.TEMPLATE), (gel, InputRole.SELECTION)), (recovered, other))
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
    forward = graph.input("pcr_forward", "Study 5′ PCR primer", MaterialKind.OLIGO)
    reverse = graph.input("pcr_reverse", "Study 3′ PCR primer", MaterialKind.OLIGO)
    phusion = graph.input("phusion", "Phusion HF polymerase", MaterialKind.CATALYST)
    amplified = graph.product("amplified_cdna", "Amplified cDNA library", MaterialKind.MOLECULAR,
                              state=molecule("Amplified library", (role("Library strands and ends unassigned"),)))
    graph.react("amplify_library", "Amplify the first-strand preparation with Phusion HF", StepKind.PCR,
                ((cdna, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (phusion, InputRole.CATALYST)), (amplified,),
                geometry=PCRGeometry.unavailable(cdna.state,
                    reason="The sample record names both primers by role. Their sequences and occupied sites remain open."))
    library_gel = graph.input("library_gel", "6% acrylamide gel", MaterialKind.SELECTION)
    library = graph.product("library_eluate", "Gel-purified cDNA library", MaterialKind.LIBRARY,
                            state=amplified.state)
    excluded = graph.product("nonselected_library_gel", "Separated library gel fractions", MaterialKind.WASTE)
    graph.react("recover_library", "Recover amplified library from acrylamide", StepKind.SELECTION,
                ((amplified, InputRole.TEMPLATE), (library_gel, InputRole.SELECTION)), (library, excluded))
    graph.discard(excluded, "Outside the recovered library fraction.")
    graph.sequence(library, SequencingPlan(
        acquired_roles=("Read 1", "Read 2"),
        limitation="GSM2459873 reports paired-end HiSeq 2500 sequencing. Physical library "
                   "ends, read lengths and sequencing-primer placement remain open.",
    ))
    graph.declare_reviewed_scope(
        ("size_selected_rna", "three_prime_adapter", "truncated_kq", "attach_three_prime",
         "three_prime_mix", "urea_page", "recover_three_prime", "five_prime_adapter", "ligase", "attach_five_prime",
         "rt_primer", "reverse_transcriptase", "reverse_transcribe", "pcr_forward", "pcr_reverse", "phusion",
         "amplify_library", "library_gel", "recover_library", "library_eluate"),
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
        info("Private preview of HEK293T fCLIP-seq using the matched sample record. "
             "The 3′ ligation-ready ends are inferred from the reported ligase requirements."),
        workflow_panel(workflow_from_protocol_graph(graph, "library_eluate")),
        info("The sample record reports paired-end HiSeq 2500 sequencing. "
             "Read lengths and primer placement remain open."),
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
    check("PCR uses the first-strand cDNA", graph.steps["amplify_library"].inputs[0].material, "cdna")
    check("Gel recovery consumes the amplified library",
          graph.steps["recover_library"].inputs[0].material, "amplified_cdna")
    check("Gel-purified library is the reported sequencing input",
          graph.terminals["library_eluate"].disposition, Disposition.SEQUENCING)
    check("Private preview has no publication marker", "data-protocol-complete=" in render_page(), False)
    check.report()
