"""FLEA-PCR preview for Henssen et al.'s DNA transposon library."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import illumina as il
import seqprimers as sp
from chemdraw import (
    Construct, Scene, Segment, complement_segments, feature, revcomp,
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
MATE_CYCLES = 300
READ_ROLES = ("Read 1", "Index 1 (i7)", "Read 2")
MISEQ_GUIDE = (
    "https://support.illumina.com/content/dam/illumina-support/documents/documentation/"
    "system_documentation/miseq/miseq-sample-sheet-quick-ref-guide-15028392-j.pdf#page=7"
)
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


def observed_library(*, anchor_first=True):
    """Represent one of the two insert orientations in the observed adapter arms."""
    amplicon_ends = (
        ("Exponential end", EXPONENTIAL, "Genomic flank"),
        ("Transposon2 end", TRANSPOSON2, "Reporter flank"),
    )
    left, right = amplicon_ends if anchor_first else amplicon_ends[::-1]
    return Construct((
        Segment("P5 / R1", il.TRUSEQ_P5_FULL, "p5", inferred=True),
        Segment(left[0], left[1], "r1"),
        Segment(left[2], "XXXXXXXX", placeholder=True),
        Segment(right[2], "XXXXXXXX", placeholder=True),
        Segment(right[0], revcomp(right[1]), "r2"),
        Segment("Ligation A", "A", inferred=True),
        Segment("R2 / i7 site", il.INDEX1_PRIMER, "r2"),
        Segment("Example i7", OBSERVED_I7, "cbc",
                feature=feature("sample_i7", "sample_index", "fixed")),
        Segment("P7 rc", il.P7_RC, "p7"),
    ), name="FLEA-PCR MiSeq library")


def sequencing_readout():
    library = observed_library()
    reverse_insert = observed_library(anchor_first=False)
    primers = sp.standard_primers(library, READ_ROLES)
    opposite_primers = sp.standard_primers(reverse_insert, READ_ROLES)
    if primers != opposite_primers:
        raise ValueError("the two observed insert orientations must have the same sequencing primers")

    read_rows = []
    prefixes = {
        "Read 1": (EXPONENTIAL, TRANSPOSON2),
        "Index 1 (i7)": (OBSERVED_I7, OBSERVED_I7),
        "Read 2": (TRANSPOSON2, EXPONENTIAL),
    }
    for primer in primers:
        role = primer.role
        expected = prefixes[role]
        hits = tuple(sp.locate(construct, primer, n=len(prefix))
                     for construct, prefix in zip((library, reverse_insert), expected))
        if any(hit is None or hit.free5 or hit.reads != prefix
               for hit, prefix in zip(hits, expected)):
            raise ValueError(f"{role}: standard primer does not reproduce the archived read start")
        first, opposite = hits
        if role == "Index 1 (i7)":
            read_rows.append(sp.read_spec(role, f"{len(first.reads)} (inferred)",
                                         f"{first.reads} · sample index for SRR2131871", "demultiplex"))
        else:
            read_rows.append(sp.read_spec(role, MATE_CYCLES,
                                         f"{first.reads}… or {opposite.reads}… · junction amplicon", "include"))

    return "\n".join((
        '<section id="sequencing-readout" class="sequencing-run"><h2>Paired-end MiSeq sequencing</h2>',
        "<p>The mates enter opposite ends of the same junction amplicon. The drawing shows "
        "Read 1 entering from the Exponential-primer end. SRR2131871 contains both insert "
        "orientations, so either mate can begin at either primer-derived end.</p>",
        sp.diagram(library, primers, caption="Inferred TruSeq primer contacts on the read-backed MiSeq library",
                   short_labels=True, feature_labels={"sample_i7": "i7"}),
        sp.read_spec_table(read_rows, "The paper reports 300 cycles per mate. Standard TruSeq "
                           "primer placement and the archived pairs determine the shown read starts. "
                           "The eight-base i7 comes from adapter read-through."),
        f'<p>The <a href="{MISEQ_GUIDE}">MiSeq sample-sheet guide</a> ties index cycles to the '
        "entered index length. Eight index cycles are inferred for the observed sample. "
        "The original run settings would require the study's sample sheet.</p>",
        "</section>",
    ))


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
        "<h2>From the genomic junction to the anchor-tagged duplex</h2>",
        "<p>The drawing compresses intervening DNA. The anchor's exact genomic contact "
        "varies by fragment.</p>",
        workflow_panel(workflow_from_protocol_graph(graph, "duplex")),
        '<p><a href="01_flea-pcr.html">Oligos, source discrepancy and read evidence</a></p>',
        sequencing_readout(),
        "</main>",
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
    page = render_page()
    check("preview duplex pairing", lint_text(page), [])
    check("readout includes both reported 300-cycle mates and the inferred index cycle count",
          ("<td>Read 1</td><td>300</td>" in page,
           "<td>Read 2</td><td>300</td>" in page,
           "<td>Index 1 (i7)</td><td>8 (inferred)</td>" in page),
          (True, True, True))
    library = observed_library()
    primers = sp.standard_primers(library, READ_ROLES)
    check("shared TruSeq primers land on the two mate arms and the eight-base i7",
          [(primer, sp.locate(library, primer, n=n).strand, sp.locate(library, primer, n=n).reads)
           for primer, n in zip(primers, (len(EXPONENTIAL), len(OBSERVED_I7), len(TRANSPOSON2)))],
          [(sp.TRUSEQ["R1"], "bottom", EXPONENTIAL),
           (sp.TRUSEQ["I1"], "bottom", OBSERVED_I7),
           (sp.TRUSEQ["R2"], "top", TRANSPOSON2)])
    check("declared readout satisfies the site build",
          sp.ensure_read_content(page, "unused", require_declared=True), page)
    check("sequencing run follows the last molecular reaction",
          page.index('id="sequencing-readout"') > page.rindex('class="chem-reaction-label"'), True)
    check.report()
