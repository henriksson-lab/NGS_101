"""FLEA-PCR preview for Henssen et al.'s DNA transposon library."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import illumina as il
from chemdraw import (
    Scene, Segment, complement_segments, feature, panel_svg, revcomp,
    workflow_from_protocol_graph, workflow_panel,
)
from page import caveat, head
from protocol_graph import (
    Disposition, InputRole, MaterialKind, ProtocolGraph, StepKind, Terminal,
)

PAGE_FILE = "flea-pcr.html"
TITLE = "FLEA-PCR for piggyBac insertion mapping"
SOURCE = "Henssen et al. eLife (2015), Fig. 5, FLEA-PCR Methods and Supplementary file 1"
BIO_LINEAR = "CATTTTGACTCACGCGGTCGT"
ANCHOR_TAG = "GTGGCACGGACTGATC"
EXPONENTIAL = "GTGGCACGGACTGCA"
TRANSPOSON2 = "ATGCACAGCGACGGATTCG"
OBSERVED_I7 = "AAGAGATC"
OPEN_CONTACT = (
    "The published exponential primer disagrees at its last two bases with the "
    "first 15 bases of the copied anchor's corresponding primer site. The MiSeq "
    "reads confirm the exponential primer sequence in the final amplicon."
)

LINEAR_COPY = (
    Segment("Bio-linear", BIO_LINEAR),
    Segment("Reporter and terminal repeat", "XXXXXXXX", placeholder=True),
    Segment("Genomic flank", "XXXXXXXX", placeholder=True),
    Segment("Hexamer site", "XXXXXX", placeholder=True),
)
ANCHOR = (
    Segment("Anchor tag", ANCHOR_TAG, "r1"),
    Segment("Degenerate contact", "NNNNNN"),
)


def copied_scene(label, *, anchored=False, extended=False):
    scene = Scene()
    scene.strand("copy", LINEAR_COPY, label=label, mod5="BioTEG")
    if anchored:
        opposite = complement_segments(LINEAR_COPY[:-1]) if extended else []
        scene.anneal("anchor", [*ANCHOR, *opposite], to="copy",
                     pair=("Degenerate contact", "Hexamer site"), label="Anchor copy" if extended else "Anchor",
                     unpaired=("Anchor tag",))
    return scene


def observed_library():
    return Scene.duplex((
        Segment("P5 / R1", il.TRUSEQ_P5_FULL, "p5", inferred=True),
        Segment("Exponential", EXPONENTIAL, "r1"),
        Segment("Flank", "XXXXXXXX", placeholder=True),
        Segment("Reporter", "XXXXXXXX", placeholder=True),
        Segment("Transposon2 rc", revcomp(TRANSPOSON2), "r2"),
        Segment("Ligation A", "A", inferred=True),
        Segment("R2 / i7 site", il.INDEX1_PRIMER, "r2"),
        Segment("Example i7", OBSERVED_I7, "cbc",
                feature=feature("sample_i7", "sample_index", "fixed")),
        Segment("P7 rc", il.P7_RC, "p7"),
    ), label="MiSeq library")


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    dna = graph.input("junction", "Reporter–genome junction", MaterialKind.MOLECULAR,
                      primary=True, state=Scene.duplex(LINEAR_COPY, label="Junction DNA"))
    linear_primer = graph.input("bio_linear", "Bio-linear", MaterialKind.OLIGO)
    pol = graph.input("linear_polymerase", "Platinum High Fidelity polymerase", MaterialKind.CATALYST)
    dntps = graph.input("dntps", "DNA nucleotide supply", MaterialKind.MOLECULAR)
    copied = graph.product("linear_copy", "Biotinylated junction strand", MaterialKind.MOLECULAR,
                           state=copied_scene("Junction copy"))
    graph.react("linear_extension", "Copy across the junction", StepKind.EXTENSION,
                ((dna, InputRole.TEMPLATE), (linear_primer, InputRole.STRUCTURAL),
                 (pol, InputRole.CATALYST), (dntps, InputRole.NUCLEOTIDES)), (copied,))

    beads = graph.input("streptavidin", "Streptavidin beads", MaterialKind.SELECTION)
    captured = graph.product("captured", "Bead-bound junction strand", MaterialKind.MOLECULAR,
                             state=copied_scene("Captured copy"))
    wash = graph.product("wash", "Capture flow-through and washes", MaterialKind.WASTE)
    graph.react("capture", "Select the biotinylated copy", StepKind.AFFINITY_CAPTURE,
                ((copied, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (captured, wash), changes_molecule=False)
    graph.discard(wash, "The wash and unbound fraction leave the selected route.")

    anchor = graph.input("anchor", "Degenerate anchor", MaterialKind.OLIGO)
    primed = graph.product("primed", "Anchor-bound junction strand", MaterialKind.MOLECULAR,
                           state=copied_scene("Captured copy", anchored=True))
    graph.react("anchor_annealing", "Pair the anchor on the genomic flank", StepKind.HYBRIDIZATION,
                ((captured, InputRole.TEMPLATE), (anchor, InputRole.STRUCTURAL)), (primed,))

    t7 = graph.input("t7_polymerase", "T7 DNA polymerase", MaterialKind.CATALYST)
    duplex = graph.product("duplex", "Anchor-tagged junction duplex", MaterialKind.MOLECULAR,
                           state=copied_scene("Captured copy", anchored=True, extended=True))
    graph.react("anchor_extension", "Copy toward the reporter", StepKind.EXTENSION,
                ((primed, InputRole.TEMPLATE), (t7, InputRole.CATALYST),
                 (dntps, InputRole.NUCLEOTIDES)), (duplex,))
    graph.mark_terminal(Terminal(duplex.id, Disposition.UNRESOLVED, OPEN_CONTACT))
    graph.declare_reviewed_scope((*graph.steps, *graph.materials),
                                 SOURCE + "; precursor only, first PCR contact open.")
    return graph


def render_page():
    graph = protocol_graph()
    return "\n".join((
        head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>',
        caveat("Unlisted preview. " + OPEN_CONTACT),
        "<h2>Paired-end MiSeq library</h2>",
        "<p>Read 1 and Read 2 enter opposite ends of the same junction amplicon. "
        "Both orientations occur in SRR2131871. The view shows Read 1 entering from "
        "the anchor side and an eight-base sample index supported by adapter read-through.</p>",
        panel_svg(observed_library().rows(), caption="Read-backed library intervals, SRR2131871"),
        "<h2>From the genomic junction to the anchor-tagged duplex</h2>",
        "<p>The drawing compresses intervening DNA. The anchor's exact genomic contact "
        "varies by fragment.</p>",
        workflow_panel(workflow_from_protocol_graph(graph, "duplex")),
        '<p><a href="01_flea-pcr.html">Oligos, source discrepancy and read evidence</a></p></main>',
    ))


def selftest():
    from checks import Check
    from lint_pairing import lint_text

    check = Check()
    check("published primer has a two-base terminal disagreement",
          (ANCHOR_TAG[:len(EXPONENTIAL) - 2] == EXPONENTIAL[:-2],
           ANCHOR_TAG[len(EXPONENTIAL) - 2:len(EXPONENTIAL)], EXPONENTIAL[-2:]),
          (True, "AT", "CA"))
    check("no fabricated sequencing lineage", list(protocol_graph().sequencing), [])
    check("preview duplex pairing", lint_text(render_page()), [])
    check.report()
