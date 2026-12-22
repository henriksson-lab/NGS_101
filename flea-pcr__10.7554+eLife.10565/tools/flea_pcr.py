"""FLEA-PCR preview for Henssen et al.'s DNA transposon library."""

from dataclasses import replace
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import illumina as il
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from chemdraw import (
    Construct, Scene, Segment, complement_segments, feature, revcomp,
    workflow_from_protocol_graph, workflow_panel,
)
from endprep import blunt_duplex_scene, dA_tail_only, dA_tailed_scene
from page import caveat, head
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (
    AnnotationSlot, Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
    SourceClaim, SourceDiscrepancy, StepKind,
)
from protocol_views import render_annotations

PAGE_FILE = "flea-pcr.html"
TITLE = "FLEA-PCR for piggyBac insertion mapping"
SOURCE = "Henssen et al. eLife (2015), Fig. 5, FLEA-PCR Methods and Supplementary file 1"
READ_SAMPLE = ("SRR2131871 (ENA archived FASTQ), first 2 MiB of each compressed mate "
               "(12,006 R1 and 12,467 R2 records), checked 2026-12-20")
BIO_LINEAR = "CATTTTGACTCACGCGGTCGT"
PRINTED_ANCHOR_TAG = "GTGGCACGGACTGATC"
# Read-backed fixed anchor tag: the Exponential primer supplies the first 15
# bases of every amplicon, and the next six template-derived bases are a fixed
# CACATC in 96% of the sampled reads before the random interval begins.
COPIED_TAG_TAIL = "CACATC"
EXPONENTIAL = "GTGGCACGGACTGCA"
ANCHOR_TAG = EXPONENTIAL + COPIED_TAG_TAIL
TRANSPOSON1 = "ATTGACAAGCACGCCTCACG"
TRANSPOSON2 = "ATGCACAGCGACGGATTCG"
# piggyBac terminal-repeat end read immediately after Transposon2 in the same
# sample (consensus of 3,002 reads, each position >= 90%), up to the TTAA target.
TR_END = "CGCTATTTAGAAAGAGAGAGCAATATTTCAAGAATGCATGCGTCAATTTTACGCAGACTATCTTTCTAGGG"
TARGET_SITE = "TTAA"
# eLife Methods, Plasmid constructs: the right piggyBac ITR as printed.
PRINTED_ITR = "CATGCGTCAATTTTACGCAGACTATCTTTCTAGGGTTAA"
OBSERVED_I7 = "AAGAGATC"
ADAPTER_STEM = 12
MATE_CYCLES = 300
READ_ROLES = ("Read 1", "Index 1 (i7)", "Read 2")
ANCHOR_NOTE = (
    "INFERRED from archived reads: the printed Anchor tag ends GTGGCACGGACTGATC, but "
    "the sampled amplicons carry GTGGCACGGACTGCA (the Exponential primer) followed by a "
    "fixed CACATC before the random contact. The model uses the read-backed tag."
)

LINEAR_COPY = (
    Segment("Bio-linear", BIO_LINEAR),
    Segment("Reporter before Transposon1", "XXXXXX", placeholder=True),
    Segment("Transposon1 site", TRANSPOSON1, inferred=True,
            note="Position inferred from the nested design; reporter map not printed"),
    Segment("Reporter between primers", "XXXXXX", placeholder=True),
    Segment("Transposon2 site", TRANSPOSON2, inferred=True),
    Segment("piggyBac terminal-repeat end", TR_END, inferred=True,
            note="Read-backed in " + READ_SAMPLE + "; its last 35 bases match the piggyBac ITR "
                 "printed in the eLife Methods (Plasmid constructs)"),
    Segment("TTAA target site", TARGET_SITE, inferred=True),
    Segment("Genomic flank", "XXXXXXXX", placeholder=True),
    Segment("Hexamer site", "XXXXXX", placeholder=True),
)
ANCHOR = (
    Segment("Anchor tag", ANCHOR_TAG, "r1", inferred=True),
    Segment("Degenerate contact", "NNNNNN"),
)


def oligo(name, sequence, **kw):
    construct = Construct((Segment(name, sequence, **kw),), name=name)
    scene = Scene()
    scene.strand(name, construct.segments)
    return construct, scene


def copied_scene(label, *, anchored=False, extended=False):
    scene = Scene()
    scene.strand("copy", LINEAR_COPY, label=label, mod5="BioTEG")
    if anchored:
        opposite = complement_segments(LINEAR_COPY[:-1]) if extended else []
        scene.anneal("anchor", [*ANCHOR, *opposite], to="copy",
                     pair=("Degenerate contact", "Hexamer site"), label="Anchor copy" if extended else "Anchor",
                     unpaired=("Anchor tag",))
    return scene


def amplicon_segments():
    """The Exponential/Transposon2 amplicon in the final-library orientation."""
    return (
        Segment("Exponential end", EXPONENTIAL, "r1"),
        Segment("Copied anchor tag end", COPIED_TAG_TAIL, inferred=True),
        Segment("Degenerate contact", "NNNNNN"),
        Segment("Genomic flank", "XXXXXXXX", placeholder=True),
        Segment("TTAA target site", revcomp(TARGET_SITE), inferred=True),
        Segment("piggyBac terminal-repeat end", revcomp(TR_END), inferred=True),
        Segment("Transposon2 end", revcomp(TRANSPOSON2), "r2"),
    )


def adapter_parts():
    """Full-length indexed TruSeq-style Y adapter, inferred from adapter read-through."""
    p5_strand = il.TRUSEQ_P5_FULL
    index_strand = il.INDEX1_PRIMER + OBSERVED_I7 + il.P7_RC
    return (
        Segment("P5 / R1 arm", p5_strand[:-ADAPTER_STEM - 1], "p5", inferred=True),
        Segment("P5-strand stem", p5_strand[-ADAPTER_STEM - 1:-1], "r1", inferred=True),
        Segment("Adapter 3′ dT", p5_strand[-1], inferred=True),
        Segment("Index-strand stem", index_strand[:ADAPTER_STEM], "r2", inferred=True),
        Segment("R2 / i7 site", il.INDEX1_PRIMER[ADAPTER_STEM:], "r2", inferred=True),
        Segment("Example i7", OBSERVED_I7, "cbc", inferred=True,
                feature=feature("sample_i7", "sample_index", "fixed")),
        Segment("P7 rc", il.P7_RC, "p7", inferred=True),
    )


def adapter_scene():
    arm, p5_stem, dt, index_stem, *index_rest = adapter_parts()
    scene = Scene()
    scene.strand("P5 strand", (arm, p5_stem, dt), label="P5-side adapter strand")
    scene.anneal("index strand", (index_stem, *index_rest), to="P5 strand",
                 pair=(index_stem.name, p5_stem.name), label="Indexed adapter strand",
                 mod5="P", unpaired=(arm.name, *(part.name for part in index_rest)))
    scene.overhang("P5 strand", dt.name, polarity="3-prime", owner="adapter")
    return scene


def ligated_scene(insert):
    arm, p5_stem, dt, index_stem, *index_rest = adapter_parts()
    tail = Segment("Insert 3′ dA", "A", inferred=True)
    opposite = complement_segments(insert)
    scene = Scene()
    scene.strand("top", (arm, p5_stem, dt, *insert, tail, index_stem, *index_rest),
                 label="Adapter-ligated junction amplicon")
    scene.anneal("bottom", (arm, p5_stem, dt, *opposite, tail, index_stem, *index_rest),
                 to="top", pair=(opposite[-1].name, insert[0].name),
                 label="Complementary ligated strand",
                 unpaired=(arm.name, *(part.name for part in index_rest)))
    for strand, body in (("top", insert), ("bottom", opposite)):
        scene.junction(strand, dt.name, body[0].name)
        scene.junction(strand, tail.name, index_stem.name)
    return scene


def observed_library(*, anchor_first=True):
    """One of the two insert orientations in the read-backed final library."""
    insert = amplicon_segments()
    if not anchor_first:
        insert = complement_segments(insert)
    arm, p5_stem, dt, index_stem, *index_rest = adapter_parts()
    return Construct((arm, p5_stem, dt, *insert, Segment("Ligation A", "A", inferred=True),
                      index_stem, *index_rest), name="FLEA-PCR MiSeq library")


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
            read_rows.append(sp.read_spec(role, "Unreported",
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
    duplex_state = copied_scene("Captured copy", anchored=True, extended=True)
    duplex = graph.product("duplex", "Anchor-tagged junction duplex", MaterialKind.MOLECULAR,
                           state=duplex_state)
    graph.react("anchor_extension", "Copy toward the reporter", StepKind.EXTENSION,
                ((primed, InputRole.TEMPLATE), (t7, InputRole.CATALYST),
                 (dntps, InputRole.NUCLEOTIDES)), (duplex,))

    # First PCR: Transposon1 copies the anchor strand through the anchor tag,
    # which creates the Exponential site for the reciprocal copy.
    t1, t1_scene = oligo("Transposon1", TRANSPOSON1)
    exp1, exp1_scene = oligo("Exponential", EXPONENTIAL)
    t1_input = graph.input("transposon1", "Transposon1", MaterialKind.OLIGO,
                           state=t1_scene, chemical_state=t1)
    exp1_input = graph.input("exponential_pcr1", "Exponential", MaterialKind.OLIGO,
                             state=exp1_scene, chemical_state=exp1)
    pcr_mix1 = graph.input("pcr1_mix", "Platinum High Fidelity PCR mix", MaterialKind.CATALYST)
    pcr1_geometry = StrandPCRGeometry(
        duplex_state, (PCRStrandContact("anchor", t1_input.id, t1, len(TRANSPOSON1)),),
        "INFERRED — Transposon1 primes on the anchor-copied strand inside the reporter "
        "(nested order; reporter map not printed). Its copy runs through the anchor tag "
        "and creates the Exponential site.", template_id=duplex.id)
    founder, = pcr1_geometry.bindings()
    first_copy = founder.product(name="Transposon1 copy")
    reciprocal = PrimerExtension(first_copy, exp1, len(EXPONENTIAL),
                                 "The Exponential primer pairs fully with the read-backed anchor-tag copy.")
    pcr1_top = [replace(part, inferred=True) if not part.placeholder else part
                for part in reciprocal.product(name="First junction amplicon")]
    pcr1 = graph.product("pcr1_product", "First junction amplicon", MaterialKind.MOLECULAR,
                         state=Scene.duplex(pcr1_top, label="First junction amplicon"), inferred=True)
    graph.react("pcr1", "Amplify from the anchor tag to Transposon1", StepKind.PCR,
                ((duplex, InputRole.TEMPLATE), (t1_input, InputRole.STRUCTURAL),
                 (exp1_input, InputRole.STRUCTURAL), (pcr_mix1, InputRole.CATALYST)),
                (pcr1,), geometry=pcr1_geometry)

    # Second, nested PCR: Transposon2 moves the reporter-side boundary inward.
    t2, t2_scene = oligo("Transposon2", TRANSPOSON2)
    exp2, exp2_scene = oligo("Exponential", EXPONENTIAL)
    t2_input = graph.input("transposon2", "Transposon2", MaterialKind.OLIGO,
                           state=t2_scene, chemical_state=t2)
    exp2_input = graph.input("exponential_pcr2", "Exponential", MaterialKind.OLIGO,
                             state=exp2_scene, chemical_state=exp2)
    pcr_mix2 = graph.input("pcr2_mix", "Platinum High Fidelity PCR mix", MaterialKind.CATALYST)
    pcr1_construct = Construct(pcr1_top, name="First junction amplicon")
    amplicon = amplicon_segments()
    if Construct(amplicon).top() not in pcr1_construct.top():
        raise ValueError("the nested amplicon must lie inside the first amplicon")
    pcr2_geometry = PCRGeometry.exact(
        pcr1_construct, PCRPrimer("Exponential", EXPONENTIAL, len(EXPONENTIAL)),
        PCRPrimer("Transposon2", TRANSPOSON2, len(TRANSPOSON2)),
        statement="The Exponential primer reuses the anchor-side end. Transposon2 lies "
                  "inside the first amplicon and reads into the terminal repeat in the archived reads.")
    pcr2 = graph.product("pcr2_product", "Nested junction amplicon", MaterialKind.MOLECULAR,
                         state=Scene.duplex(amplicon, label="Nested junction amplicon"), inferred=True)
    graph.react("pcr2", "Amplify the junction with Transposon2", StepKind.PCR,
                ((pcr1, InputRole.TEMPLATE), (exp2_input, InputRole.STRUCTURAL),
                 (t2_input, InputRole.STRUCTURAL), (pcr_mix2, InputRole.CATALYST)),
                (pcr2,), geometry=pcr2_geometry)

    kapa = graph.input("kapa_end_prep", "KAPA Hyper end repair and A-tailing enzymes",
                       MaterialKind.CATALYST)
    insert = Construct(amplicon, name="Nested junction amplicon")
    tailed_state = dA_tailed_scene(dA_tail_only(insert, top_five_prime_phosphate=True,
                                                bottom_five_prime_phosphate=True, inferred=True),
                                   label="End-prepared junction amplicon")
    tailed = graph.product("tailed_product", "End-prepared junction amplicon", MaterialKind.MOLECULAR,
                           state=tailed_state, inferred=True)
    graph.react("end_prep", "Repair the ends and add a 3′ dA", StepKind.TAILING,
                ((pcr2, InputRole.TEMPLATE), (kapa, InputRole.CATALYST),
                 (dntps, InputRole.NUCLEOTIDES)), (tailed,))

    adapters = adapter_scene()
    adapter = graph.input("idt_adapter", "IDT indexed Illumina adapter (one of 12)",
                          MaterialKind.ADAPTER, state=adapters)
    ligase = graph.input("kapa_ligase", "KAPA Hyper ligation enzyme", MaterialKind.CATALYST)
    adapter_end, = adapters.overhangs
    geometry = AdapterLigationGeometry.known(
        "cohesive", tailed_state, adapters,
        statement="INFERRED — read-through in SRR2131871 shows the full P5-side arm and "
                  "the full indexed P7-side arm joined to the amplicon by one A. A TruSeq-style "
                  "3′ dT adapter contacts the 3′ dA at each end.",
        contact_pairs=tuple((adapter_end, end) for end in tailed_state.overhangs))
    library = graph.product("library", "Adapter-ligated junction library", MaterialKind.LIBRARY,
                            state=ligated_scene(amplicon), inferred=True)
    graph.react("ligation", "Ligate indexed adapters to both ends", StepKind.LIGATION,
                ((tailed, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (library,), geometry=geometry)

    final = observed_library()
    graph.sequence(library, SequencingPlan(
        library=final, primers=tuple(sp.standard_primers(final, READ_ROLES)),
        acquired_roles=("Read 1", "Read 2"),
        read_lengths={"Read 1": MATE_CYCLES, "Read 2": MATE_CYCLES},
        unassigned_roles=("Index 1 (i7)",),
    ))
    graph.annotate(SourceDiscrepancy(
        duplex.id, "Printed Anchor tag and the sequenced anchor-side end",
        (SourceClaim("eLife Supplementary file 1, Table 1 and Protocol Exchange 2015.071, Reagents",
                     "Anchor 5′-GTGGCACGGACTGATCNNNNN(N)-3′; Exponential 5′-GTGGCACGGACTGCA-3′."),
         SourceClaim("SRA SRR2131871 (HEK293 PGBD5, PB-EF1-NEO), archived FASTQ prefix",
                     "5,391 reads start with the Exponential primer; 96% continue with a fixed "
                     "CACATC before random bases. No read contains GTGGCACGGACTGATC.")),
        "The model uses the read-backed anchor tag GTGGCACGGACTGCACACATC, on which the printed "
        "Exponential primer pairs fully.",
        "As printed, the Exponential primer would end in two mismatched bases on the copied tag, "
        "and the six bases after it would include five random positions. The archived amplicons "
        "instead show six fixed bases after the primer.",
        "The bases under the primer (positions 1–15) are primer-derived in every read, so the "
        "physical anchor's 14th and 15th bases are inferred from full primer pairing."))
    graph.declare_reviewed_scope((*graph.steps, *graph.materials),
                                 SOURCE + "; anchor tag, terminal-repeat end and adapters read-backed in "
                                 + READ_SAMPLE + ".")
    return graph


def render_page():
    graph = protocol_graph()
    return "\n".join((
        head(TITLE), f'<main class="wrap" data-protocol-complete="true"><h1>{TITLE}</h1>',
        caveat("INFERRED regions: the anchor tag, the terminal-repeat end, "
               "the Transposon1 position and the adapters come from archived reads or the "
               "nested design, as marked."),
        render_annotations(graph, AnnotationSlot.INTRO),
        "<h2>From the genomic junction to the indexed MiSeq library</h2>",
        "<p>The drawing compresses intervening DNA. The anchor's exact genomic contact "
        "varies by fragment.</p>",
        workflow_panel(workflow_from_protocol_graph(graph, "library")),
        '<p><a href="01_flea-pcr.html">Oligos, source discrepancy and read evidence</a></p>',
        sequencing_readout(),
        "</main>",
    ))


def selftest():
    from checks import Check
    from lint_pairing import lint_text

    check = Check()
    check("printed anchor tag disagrees with the Exponential primer at its 3′ end",
          (PRINTED_ANCHOR_TAG[:len(EXPONENTIAL) - 2] == EXPONENTIAL[:-2],
           PRINTED_ANCHOR_TAG[len(EXPONENTIAL) - 2:len(EXPONENTIAL)], EXPONENTIAL[-2:]),
          (True, "AT", "CA"))
    check("printed piggyBac ITR ends the read-backed terminal-repeat interval",
          (TR_END + TARGET_SITE).endswith(PRINTED_ITR), True)
    check("page carries the publishable endpoint marker",
          'data-protocol-complete="true"' in render_page(), True)
    check("the readout follows the ligated library", list(protocol_graph().sequencing), ["library"])
    page = render_page()
    check("preview duplex pairing", lint_text(page), [])
    check("readout includes both reported 300-cycle mates and keeps index cycles unreported",
          ("<td>Read 1</td><td>300</td>" in page,
           "<td>Read 2</td><td>300</td>" in page,
           "<td>Index 1 (i7)</td><td>Unreported</td>" in page),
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
