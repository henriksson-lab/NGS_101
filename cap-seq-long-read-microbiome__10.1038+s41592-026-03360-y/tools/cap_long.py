"""Partial CAP-seq molecular route from the journal figures and oligo workbook."""

from dataclasses import replace
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import nextera as nx
from chemdraw import (
    Construct, MolecularState, Row, Scene, Segment, complement_segments, feature, panel, revcomp,
    workflow_from_protocol_graph, workflow_panel,
)
from page import caveat, head
from pcr import PCRGeometry, PrimerExtension
from protocol_graph import (
    InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceItem, StepKind,
)
from protocol_model import molecule
from seqprimers import read_spec, read_spec_table
from tagmentation import compact_gapped_duplex

PAGE_FILE = "cap-long.html"
TITLE = "CAP-seq (long-read microbiome)"
ARTICLE = "https://doi.org/10.1038/s41592-026-03360-y"
METHODS = "Li et al., Nature Methods (2026), Figure 1 and library preparation Methods"
OLIGOS = "Li et al., Nature Methods (2026), Supplementary Table 1, Primers_&_sequences"
PROTOCOL = "https://doi.org/10.17504/protocols.io.yxmvm8rp6g3p/v1"
ABCLONAL = "https://img.abclonal.com/abclonal-manage/Datasheet/NGS/RK20239.pdf"
HOLD = "The MDA priming reagent and exact Nanopore end preparation remain unresolved."

N7 = "GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG"
N5 = "CTGTCTCTTATACACATCTGACGCTGCCGACGA"
FORWARD = "CTACACGACGCTCTTCCGATCT"
REVERSE = "TCGTCGGCAGCGTC"
CELL_BARCODE = "NNNNNNNACAGNNNNNNNGTCANNNNNNN"
BEAD_N7 = "GTCTCGTGGGCTCGG"
BARCODE = feature("cap_cell", "cell_barcode", "combinatorial")
STAGGER = Segment("Stagger", "N" * nx.TAGMENTATION_GAP, "insert", placeholder=True)
TAGGED_INSERT = Segment("Shared genomic DNA", "N" * 9, "insert", placeholder=True)
GENOMIC_FRAGMENT = Segment("Genomic fragment", STAGGER.top + TAGGED_INSERT.top + STAGGER.top,
                           "insert", placeholder=True)
READ_INTERVAL = (
    Segment("PCR handle", FORWARD, "r1"),
    Segment("Cell barcode", CELL_BARCODE, "cbc", feature=BARCODE),
    Segment("N7", N7, "s7"),
    GENOMIC_FRAGMENT,
    Segment("N5", N5, "s5"),
)
READ = read_spec(
    "Sequencing output", None, "Inline cell barcode and genomic fragment", "extract_then_include"
)

AMPLICON_INTERVAL = tuple(replace(segment, inferred=True) for segment in READ_INTERVAL)
BEAD_PRIMER = Construct((*READ_INTERVAL[:2], Segment("N7 handle", BEAD_N7, "s7")),
                        name="Released barcode-bead primer")


def tagmented_duplex():
    """One inferred, unlike-ended CAP-seq fragment before gap filling."""
    n5_transfer = revcomp(N5)
    if N7 != BEAD_N7 + nx.ME or n5_transfer != REVERSE + nx.ME:
        raise ValueError("The CAP-seq handles must abut the canonical transferred mosaic ends")

    me = Segment("Mosaic end", nx.ME, "me", inferred=True)
    shared_reverse, = complement_segments((TAGGED_INSERT,))
    scene = Scene()
    scene.strand("n7_transfer", (
        Segment("N7 handle", BEAD_N7, "s7", inferred=True), me, STAGGER, TAGGED_INSERT,
    ), label="N7-bearing strand")
    scene.anneal("n5_transfer", (
        Segment("N5 handle", REVERSE, "s5", inferred=True), me, STAGGER, shared_reverse,
    ), to="n7_transfer", pair=(shared_reverse.name, TAGGED_INSERT.name), label="N5-bearing strand")
    for shorter, partner in (("n7_partner", "n7_transfer"), ("n5_partner", "n5_transfer")):
        short = Segment("ME complement", nx.ME_RC, "me", inferred=True)
        scene.anneal(shorter, (short,), to=partner, pair=(short.name, me.name), label="")
    return compact_gapped_duplex(
        scene, top="n7_transfer", bottom="n5_transfer",
        left_short="n7_partner", right_short="n5_partner", gap_nt=nx.TAGMENTATION_GAP,
    )


def bead_extension():
    """Check the inferred bead-primer contact after copying the tagmented ends."""
    n7_region = (
        Segment("N7 handle", BEAD_N7, "s7", inferred=True),
        Segment("Mosaic end", nx.ME, "me", inferred=True),
    )
    template = Construct(complement_segments((*n7_region, *AMPLICON_INTERVAL[3:])),
                         name="Inferred N7-complement template")
    return PrimerExtension(template, BEAD_PRIMER, anneal_nt=len(BEAD_N7),
                           statement="The bead primer uses the 15-base N7 complement.")


def inventory(label, contents):
    """Describe retained material when its molecular geometry is unassigned."""
    return MolecularState(label, (Row(chunks=[(contents, None, False)]),))


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=METHODS)
    current = graph.input(
        "sample", "Microbial cell suspension", MaterialKind.MOLECULAR, primary=True,
        state=inventory("Microbial cell suspension", "Genomic DNA inside intact cells"),
    )

    def step(identifier, label, kind, product, *reagents, state=None, contents="", geometry=None,
             reason="", product_kind=MaterialKind.MOLECULAR, changes_molecule=True):
        nonlocal current
        outcome = graph.product(
            f"{identifier}_product", product, product_kind,
            state=state if state is not None else inventory(product, contents),
        )
        graph.react(
            identifier, label, kind, ((current, InputRole.TEMPLATE), *reagents), (outcome,),
            geometry=geometry, reason=reason, changes_molecule=changes_molecule,
        )
        current = outcome

    step("encapsulate", "1. Enclose individual microbial cells", StepKind.GENERIC,
         "Cell inside a permeable hydrogel capsule",
         contents="Genomic DNA remains inside the cell.", changes_molecule=False)
    step("lyse", "2. Release genomic DNA inside the capsule", StepKind.GENERIC,
         "Intracapsular genomic DNA", contents="The shell retains the released genome.")
    phi29 = graph.input("phi29", "Phi29 polymerase", MaterialKind.CATALYST)
    pyrophosphatase = graph.input("pyrophosphatase", "Inorganic pyrophosphatase", MaterialKind.CATALYST)
    step("amplify", "3. Copy the retained genome by MDA", StepKind.EXTENSION,
         "MDA-amplified genomic DNA in the capsule",
         (phi29, InputRole.CATALYST), (pyrophosphatase, InputRole.CATALYST),
         state=Scene.duplex((Segment("Genomic DNA", "N" * 31, "insert", placeholder=True),),
                            label="Local duplex window in the amplified genomic DNA"))
    adapters = graph.input("tn5_adapters", "N7 and N5 adapter intervals", MaterialKind.ADAPTER,
                           source=OLIGOS)
    tn5 = graph.input("tn5", "ABclonal Tag Enzyme T50", MaterialKind.CATALYST)
    step("tagment", "4. Fragment and tag the amplified DNA", StepKind.TAGMENTATION,
         "Tn5-tagged genomic fragments in the capsule",
         (tn5, InputRole.CATALYST), (adapters, InputRole.STRUCTURAL),
         state=tagmented_duplex())
    polymerases = graph.input("linear_polymerases", "Phusion and Deep Vent polymerases",
                              MaterialKind.CATALYST)
    step("gap_fill", "5a. Fill the staggered ends in the barcoding droplets", StepKind.EXTENSION,
         "Inferred gap-filled duplex", (polymerases, InputRole.CATALYST),
         state=Scene.duplex(AMPLICON_INTERVAL[2:], label="Inferred filled duplex"),
         reason="Inferred from the initial extension and the complementary N7 site required for bead priming.")
    beads = graph.input("bead_oligo", "Released barcode-bead primer", MaterialKind.OLIGO,
                        state=molecule(BEAD_PRIMER.name, tuple(BEAD_PRIMER)), source=OLIGOS)
    step("barcode", "5b. Extend the barcode-bead primer", StepKind.EXTENSION,
         "Capsule-barcoded genomic fragments",
         (beads, InputRole.STRUCTURAL), (polymerases, InputRole.CATALYST),
         state=molecule("Inferred barcoded copy", AMPLICON_INTERVAL))
    step("release", "6. Dissolve the capsules and pool the DNA", StepKind.GENERIC,
         "Released barcoded fragments in bulk",
         state=current.state, changes_molecule=False)
    forward = graph.input("forward", "Bulk PCR forward primer", MaterialKind.OLIGO,
                          state=molecule("Bulk PCR forward primer", (Segment("Forward", FORWARD),)),
                          source=OLIGOS)
    reverse = graph.input("reverse", "Bulk PCR reverse primer", MaterialKind.OLIGO,
                          state=molecule("Bulk PCR reverse primer", (Segment("Reverse", REVERSE),)),
                          source=OLIGOS)
    step("bulk_pcr", "7. Amplify barcoded fragments in bulk", StepKind.PCR,
         "Amplified barcode-bearing fragments",
         (forward, InputRole.STRUCTURAL), (reverse, InputRole.STRUCTURAL),
         state=Scene.duplex(AMPLICON_INTERVAL, on="PCR handle",
                            label="Inferred PCR duplex"),
         geometry=PCRGeometry.unavailable(
             current.state, reason="The workbook identifies the primer sequences and the two read "
             "handles. The pre-PCR strand geometry is unresolved.",
         ))
    step("nanopore", "8. Prepare the library for Nanopore sequencing", StepKind.MAGIC,
         "Nanopore library · adapter ends unresolved",
         state=molecule("Reported read interval", READ_INTERVAL), reason=HOLD,
         product_kind=MaterialKind.LIBRARY)
    graph.sequence(current, SequencingPlan(acquired_roles=("Nanopore long read",), limitation=HOLD))
    graph.declare_reviewed_scope(tuple(graph.steps), METHODS)
    graph.declare_reviewed_scope(("sample", "phi29", "pyrophosphatase", "tn5", "linear_polymerases"), METHODS)
    graph.declare_reviewed_scope(
        ("tn5_adapters", "bead_oligo", "forward", "reverse", "nanopore_product"), OLIGOS,
    )
    graph.add_source_item(SourceItem("mda_initiation", "Study-specific MDA priming reagent", PROTOCOL))
    graph.add_source_item(SourceItem("nanopore_ends", "Exact Nanopore preparation for the CAP-seq amplicons", ARTICLE))
    return graph


def render_page():
    graph = protocol_graph()
    route = workflow_from_protocol_graph(
        graph, "nanopore_product", stop_steps=frozenset({"amplify"}),
    )
    return "\n".join((
        head(TITLE),
        f'<main class="wrap" data-check-reaction-output-sequence="true"><h1>{TITLE}</h1>',
        caveat("Source-limited preview based on the published Methods and detailed protocol. "
               "The oligo workbook supplies the displayed read sequence. " + HOLD),
        '<p>CAP-seq gives the genomic fragments from one microbial compartment a shared '
        'barcode, so their long reads can be grouped after the capsules are pooled.</p>',
        '<h2 id="step-by-step-protocol">Step-by-step protocol</h2>',
        '<details><summary>1–3. Encapsulation, lysis and genome amplification (MDA)</summary>'
        '<ol><li>Enclose microbial cells in permeable hydrogel capsules.</li>'
        '<li>Lyse the cells and retain the released genomes inside the capsules.</li>'
        '<li>Copy the genomic DNA by multiple displacement amplification using Phi29 polymerase '
        'and pyrophosphatase. The initiating primer is unresolved.</li></ol>'
        '<p>The article and protocol v1 give different dNTP entries for the MDA mix '
        '(20 mM and 2 mM, respectively). The concentration basis remains open. '
        f'<a href="{PROTOCOL}">Protocol v1, steps 31–36</a></p></details>',
        '<p>The tagmentation drawing follows one inferred N7/N5 fragment. '
        'Tn5 leaves a nine-base gap beside each recessed 3′ end. The filled duplex '
        'and bead-primer contact are inferred from the initial extension and the published oligos. '
        'The genomic insert is compressed.</p>',
        workflow_panel(route, caption="CAP-seq molecular workflow from tagmentation"),
        '<details><summary>How the bead primer binds the copied N7 handle</summary>',
        panel(bead_extension().rows(), caption="Inferred CAP-seq bead-primer contact"),
        f'<p>The tagmented duplex follows the <a href="{ABCLONAL}#page=6">T50 vendor diagram</a> '
        'and uses the two adapter sequences from the CAP-seq workbook.</p></details>',
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        read_spec_table((READ,), "The last drawing shows the workbook’s 5′→3′ read interval. "
                        "The 29-base cell barcode includes two fixed four-base linkers. "
                        "The Nanopore adapter ends and entry geometry remain unresolved."),
        '</section>',
        f'<p><a href="{ARTICLE}">Nature Methods article</a></p>',
        '</main>',
    ))


def selftest():
    from checks import Check
    from lint_pairing import lint_text
    from presentation_audit import placeholder_outputs
    from readout_order import early_output_views

    check = Check()
    check("bead contact matches the N7 handle", N7.startswith(BEAD_N7), True)
    check("reverse primer matches the N5 end in read orientation", N5.endswith(revcomp(REVERSE)), True)
    check("cell barcode span including linkers", len(CELL_BARCODE), 29)
    graph = protocol_graph()
    check("unresolved chemistry keeps the graph unpublished", graph.publishable, False)
    tagged = graph.materials["tagment_product"].state
    barcoded = graph.materials["barcode_product"].state
    pooled = graph.materials["release_product"].state
    check("N7 and N5 are transferred to opposite strands in their 5′ orientations",
          (tagged.strands["n7_transfer"].segs[0].top, tagged.strands["n5_transfer"].segs[0].top,
           tagged.strands["n7_transfer"].rev, tagged.strands["n5_transfer"].rev),
          (BEAD_N7, REVERSE, False, True))
    check("both recessed 3′ ends are nine bases short of the non-transferred mosaic ends",
          (tagged.strands["n5_transfer"].col - tagged.strands["n7_partner"].end(),
           tagged.strands["n5_partner"].col - tagged.strands["n7_transfer"].end()),
          (nx.TAGMENTATION_GAP, nx.TAGMENTATION_GAP))
    check("the inferred bead extension generates the full reported barcode-bearing interval",
          bead_extension().product().top(), Construct(barcoded.strands["molecule"].segs).top())
    check("pooling preserves the barcode-bearing strand", pooled, barcoded)
    check("the inferred amplicon carries the same barcode as the reported read",
          AMPLICON_INTERVAL[1].feature, barcoded.strands["molecule"].segs[1].feature)
    page = render_page()
    check("every open reaction outputs concrete DNA", placeholder_outputs(page), [])
    check("sequencing readout follows preparation", early_output_views(page), ())
    check("preview pairing", lint_text(page), [])
    check.report()
