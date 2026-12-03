"""Private RNP-MaP preview of the mammalian cDNA-to-library handoff."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from chemdraw import workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SourceItem, StepKind, Terminal
from protocol_model import molecule, role

PAGE_FILE = "rnp-map.html"
SOURCE = ("Weidmann et al., doi:10.1038/s41587-020-0709-7, Methods, "
          "Second-strand synthesis, fragmentation and amplification of long RNA MaP libraries")


def protocol_graph():
    graph = ProtocolGraph("RNP-MaP", authority=SOURCE, representation="published_instance")
    first = graph.input(
        "buffer_exchanged_cdna", "Buffer-exchanged products of randomly primed MaP RT", MaterialKind.MOLECULAR,
        state=molecule("First-strand cDNA preparation", (role("randomly primed cDNA in the recovered mixture"),)),
        primary=True,
    )
    enzymes = graph.input("second_strand_mix", "NEBNext Second Strand Synthesis Enzyme Mix", MaterialKind.CATALYST)
    buffer = graph.input("second_strand_buffer", "Second Strand Synthesis Reaction Buffer", MaterialKind.CONDITION)
    duplex_state = molecule("Duplex DNA preparation", (role("double-stranded cDNA and shorter products"),))
    duplex = graph.product("duplex_cdna", "Second-strand synthesis products", MaterialKind.MOLECULAR,
                           state=duplex_state)
    graph.react("second_strand", "Convert buffer-exchanged cDNA to double-stranded DNA", StepKind.EXTENSION,
                ((first, InputRole.TEMPLATE), (enzymes, InputRole.CATALYST), (buffer, InputRole.CONDITION)),
                (duplex,))
    beads = graph.input("spri", "SPRI cleanup that favors longer dsDNA products", MaterialKind.CONDITION)
    recovered = graph.product(
        "recovered_duplex", "Eluted dsDNA used for cytoplasmic-library fragmentation", MaterialKind.MOLECULAR,
        state=molecule("Recovered duplex fraction", (role("size-enriched double-stranded cDNA"),)),
    )
    separated = graph.product("cleanup_remainder", "Physically separated SPRI fraction", MaterialKind.WASTE)
    graph.react("recover_duplex", "Recover the longer-enriched duplex fraction", StepKind.CLEANUP,
                ((duplex, InputRole.TEMPLATE), (beads, InputRole.CONDITION)), (recovered, separated))
    graph.discard(separated, "The selected eluate proceeds. Fractional recovery and depletion are unquantified.")
    graph.mark_terminal(Terminal(
        recovered.id, Disposition.UNRESOLVED,
        "Input to Nextera XT tagmentation for the total-cytoplasmic-RNA route; precise library geometry remains open.",
    ))
    graph.declare_reviewed_scope(
        ("buffer_exchanged_cdna", "second_strand_mix", "second_strand_buffer", "second_strand", "spri", "recover_duplex"),
        SOURCE,
    )
    graph.add_source_item(SourceItem("nebnext", "Second-strand reagent mechanism and exact precursor geometry",
                                     "NEBNext Second Strand Synthesis Enzyme Mix and Reaction Buffer, study-era version"))
    graph.add_source_item(SourceItem("nextera_xt", "Tagmentation, neutralization, and indexing geometry",
                                     "Illumina Nextera XT DNA Library Prep Kit, study-era version"))
    return graph


def render_page():
    graph = protocol_graph()
    return "\n".join([
        head("RNP-MaP"), '<main class="wrap"><h1>RNP-MaP</h1>',
        '<p><a href="01_identity.html">Research notes</a></p>',
        info(SOURCE),
        info("Private preview of the library handoff for mammalian total cytoplasmic RNA."),
        workflow_panel(workflow_from_protocol_graph(graph, "recovered_duplex")),
        info("The study uses the selected duplex eluate for Nextera XT tagmentation. "
             "Targeted short-RNA amplicons and Xist/XIST capture use distinct library paths."),
        "</main>",
    ])


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("Second-strand synthesis consumes buffer-exchanged MaP cDNA",
          graph.steps["second_strand"].inputs[0].material, "buffer_exchanged_cdna")
    check("The SPRI handoff consumes the second-strand reaction products",
          graph.steps["recover_duplex"].inputs[0].material, "duplex_cdna")
    check("The recovered duplex is the unresolved library precursor",
          graph.terminals["recovered_duplex"].disposition, Disposition.UNRESOLVED)
    check("Private preview has no publication marker", "data-protocol-complete=" in render_page(), False)
    check.report()
