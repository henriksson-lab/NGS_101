"""Private DREAM preview from sequential digestion to adapter-ready ends."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Scene, Segment, revcomp, workflow_from_protocol_graph, workflow_panel
from adapter_ligation import reported_adapter_end
from page import head, info
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SourceItem, StepKind, Terminal
from restriction import Digest, RestrictionEnzyme

PAGE_FILE = "dream.html"
TITLE = "DREAM — methylation-sensitive restriction end signatures"
SOURCE = "Jelinek et al. (2012), doi:10.4161/epi.22552, Figure 1A and DREAM Methods p. 1376"
SMAI = Digest(RestrictionEnzyme("SmaI", "CCCGGG", 3, 3), "N", "N")
XMAI = Digest(RestrictionEnzyme("XmaI", "CCCGGG", 1, 5), "N", "N")
XMAI_FILL = XMAI.fill_in()


def end_classes(*, after_xmai=False, tailed=False):
    """Show one right-hand end from each selected product class."""
    scene = Scene()
    for cut in (SMAI, XMAI):
        if cut is XMAI and not after_xmai:
            site = Segment("uncut methylated site", cut.enzyme.site, inferred=True)
            scene.strand("uncut", [site], label="XmaI substrate retained after SmaI")
            continue
        name = cut.enzyme.name
        paired = Segment("paired restriction end", cut.enzyme.site[cut.enzyme.bottom_cut:])
        top = [paired, Segment("genomic flank", "N", placeholder=True)]
        bottom = [Segment("opposite genomic flank", "N", placeholder=True),
                  Segment("opposite paired restriction end", revcomp(paired.top))]
        if cut is XMAI:
            top.insert(0, Segment("XmaI cohesive end", cut.enzyme.overhang))
            if tailed:
                bottom.append(Segment("new fill-in bases", XMAI_FILL.right_new_bottom))
        if tailed:
            bottom.append(Segment("unpaired 3′ dA tail", "A"))
        scene.strand(name, top, label=f"Representative {name} end")
        scene.anneal(name + " opposite", bottom, to=name,
                     pair=("opposite paired restriction end", paired.name),
                     unpaired=("unpaired 3′ dA tail",))
        if tailed:
            scene.overhang(name + " opposite", "unpaired 3′ dA tail",
                           polarity="3-prime", owner="substrate")
    return scene


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    source = graph.input("gdna", "Human genomic DNA with calibration standards",
                         MaterialKind.MOLECULAR, primary=True,
                         state=Scene.duplex([Segment("CCCGGG recognition site", "CCCGGG")]))
    smai = graph.input("smai", "SmaI endonuclease", MaterialKind.CATALYST)
    blunt = graph.product("after_smai", "Blunt SmaI fragments and remaining uncleaved sites",
                          MaterialKind.MOLECULAR, state=end_classes())
    graph.react("smai_digest", "Digest the selected unmethylated sites with SmaI", StepKind.DIGESTION,
                ((source, InputRole.TEMPLATE), (smai, InputRole.CATALYST)), (blunt,))
    xmai = graph.input("xmai", "XmaI endonuclease", MaterialKind.CATALYST)
    digested = graph.product("after_xmai", "Mixed blunt and cohesive-end fragment classes",
                             MaterialKind.MOLECULAR, state=end_classes(after_xmai=True))
    graph.react("xmai_digest", "Cut remaining susceptible sites with XmaI in the same digest",
                StepKind.DIGESTION, ((blunt, InputRole.TEMPLATE), (xmai, InputRole.CATALYST)), (digested,))
    column = graph.input("column", "QIAquick PCR purification", MaterialKind.SELECTION)
    eluate = graph.product("purified_dna", "Column-recovered fragments", MaterialKind.MOLECULAR,
                           state=digested.state)
    waste = graph.product("column_waste", "Removed column fractions", MaterialKind.WASTE)
    graph.react("purify", "Purify and recover digested DNA", StepKind.CLEANUP,
                ((digested, InputRole.TEMPLATE), (column, InputRole.SELECTION)), (eluate, waste))
    graph.discard(waste, "Removed during column cleanup. Exact composition unresolved.")
    klenow = graph.input("klenow", "Klenow exo− polymerase", MaterialKind.CATALYST)
    nucleotides = graph.input("nucleotides", "dCTP, dGTP and dATP", MaterialKind.MOLECULAR)
    ready = graph.product("tailed_dna", "Filled and dA-tailed representative fragment ends",
                          MaterialKind.MOLECULAR, state=end_classes(after_xmai=True, tailed=True))
    graph.react("fill_and_tail", "Fill XmaI recesses and dA-tail both fragment classes",
                StepKind.EXTENSION, ((eluate, InputRole.TEMPLATE), (klenow, InputRole.CATALYST),
                                     (nucleotides, InputRole.STRUCTURAL)), (ready,))
    guide = "Cited Quail et al. 2008, Fig. 1 and Supplementary Protocols 2 and 4"
    adapter = graph.input("paired_adapter", "Conditional historical Illumina paired-end adapter",
                          MaterialKind.ADAPTER, source=guide, inferred=True)
    ligase = graph.input("ligase", "DNA ligase", MaterialKind.CATALYST)
    adapted = graph.product("adapted_dna", "Adapter-ligation products and reaction companions",
                            MaterialKind.MOLECULAR, inferred=True)
    geometry = reported_adapter_end(
        "Paired-end adapter reference", kind="cohesive", polarity="3-prime",
        terminal_sequence="T", substrate_scenes=(ready.state,), inferred=True,
        statement="The cited paired-end library guide establishes the A:T end class. "
                  "The exact study adapter choice and complete sealed strands remain open.")
    graph.react("ligate", "INFERRED — attach paired-end adapters to either prepared end class",
                StepKind.LIGATION,
                ((ready, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (adapted,), geometry=geometry, source=guide)
    gel = graph.input("size_selection_gel", "Agarose gel with a 100-bp DNA ladder", MaterialKind.SELECTION)
    short = graph.product("short_gel_eluate", "DNA recovered from the 250–350 bp slice",
                          MaterialKind.MOLECULAR)
    long = graph.product("long_gel_eluate", "DNA recovered from the 350–500 bp slice",
                         MaterialKind.MOLECULAR)
    remainder = graph.product("gel_remainder", "Material outside the two recovered slices",
                              MaterialKind.MOLECULAR)
    graph.react("select_gel_slices", "Recover two apparent library-size fractions",
                StepKind.SELECTION, ((adapted, InputRole.TEMPLATE), (gel, InputRole.SELECTION)),
                (short, long, remainder), source=SOURCE)
    for fraction in (short, long):
        graph.mark_terminal(Terminal(fraction.id, Disposition.UNRESOLVED,
                                     "Separate input to the reported iProof amplification."))
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 "Fate and composition outside the recovered gel slices are unassigned."))
    graph.add_source_item(SourceItem(
        "library", "Adapter, ligation and PCR geometry after the dA-tailed intermediate",
        "The source allows paired-end or barcoded TruSeq adapters. The cited paired-end protocol supports the dT end class. Verify the study-specific stock and its complete oligos before assembling the library.",
    ))
    return graph


def render_page():
    graph = protocol_graph()
    return "".join((
        head(TITLE), '<main class="wrap"><h1>' + TITLE + '</h1>',
        info(SOURCE), '<p><a href="01_dream.html">Research notes</a></p>',
        info("Private preview through the recovered gel fractions. Study-specific adaptor, amplification and acquisition geometry remain open."),
        workflow_panel(workflow_from_protocol_graph(graph, "short_gel_eluate")), "</main>",
    ))


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("SmaI starts the representative blunt fragment at GGG", SMAI.right_top, "GGGN")
    check("XmaI starts the representative fragment at CCGGG", XMAI.right_top, "CCGGGN")
    check("XmaI recess fill derives from the cohesive end", XMAI_FILL.right_new_bottom, "CCGG")
    check("Amplification and sequencing stay outside this preview", bool(graph.sequencing), False)
    check.report()
