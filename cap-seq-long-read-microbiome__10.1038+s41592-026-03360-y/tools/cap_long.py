"""Partial CAP-seq molecular route from the journal figures and oligo workbook."""

from dataclasses import replace
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import (
    MolecularState, Row, Scene, Segment, feature, revcomp,
    workflow_from_protocol_graph, workflow_panel,
)
from page import caveat, head
from pcr import PCRGeometry
from protocol_graph import (
    InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceItem, StepKind,
)
from protocol_model import molecule, role
from seqprimers import read_spec, read_spec_table

PAGE_FILE = "cap-long.html"
TITLE = "CAP-seq (long-read microbiome)"
ARTICLE = "https://doi.org/10.1038/s41592-026-03360-y"
METHODS = "Li et al., Nature Methods (2026), Figure 1 and library preparation Methods"
OLIGOS = "Li et al., Nature Methods (2026), Supplementary Table 1, Primers_&_sequences"
PROTOCOL = "https://doi.org/10.17504/protocols.io.yxmvm8rp6g3p/v1"
HOLD = "The MDA priming reagent and exact Nanopore end preparation remain unresolved."

N7 = "GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG"
N5 = "CTGTCTCTTATACACATCTGACGCTGCCGACGA"
FORWARD = "CTACACGACGCTCTTCCGATCT"
REVERSE = "TCGTCGGCAGCGTC"
CELL_BARCODE = "NNNNNNNACAGNNNNNNNGTCANNNNNNN"
BEAD_N7 = "GTCTCGTGGGCTCGG"
BARCODE = feature("cap_cell", "cell_barcode", "combinatorial")
READ_INTERVAL = (
    Segment("PCR handle", FORWARD, "r1"),
    Segment("Cell barcode", CELL_BARCODE, "cbc", feature=BARCODE),
    Segment("N7", N7, "s7"),
    Segment("Genomic fragment", "N" * 9, "insert", placeholder=True),
    Segment("N5", N5, "s5"),
)
READ = read_spec(
    "Sequencing output", None, "Inline cell barcode and genomic fragment", "extract_then_include"
)

# A read-compatible strand is followed through the workflow. The figure and
# workbook constrain these intervals, while the full pre-PCR ends remain open.
TAGGED_INTERVAL = (
    replace(READ_INTERVAL[2], inferred=True),
    role("Genomic fragment", tag="insert"),
)
BARCODED_INTERVAL = (
    *(replace(segment, inferred=True) for segment in READ_INTERVAL[:2]),
    Segment("Bead N7", BEAD_N7, "s7", inferred=True),
    role("Copied fragment", tag="insert"),
)
AMPLICON_INTERVAL = tuple(replace(segment, inferred=True) for segment in READ_INTERVAL)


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
    tn5 = graph.input("tn5", "Tn5 transposase", MaterialKind.CATALYST, source=OLIGOS)
    step("tagment", "4. Fragment and tag the amplified DNA", StepKind.TAGMENTATION,
         "Tn5-tagged genomic fragments in the capsule",
         (tn5, InputRole.CATALYST), (adapters, InputRole.STRUCTURAL),
         state=molecule("Inferred N7-bearing strand interval", TAGGED_INTERVAL))
    beads = graph.input("bead_oligo", "Barcode bead oligo", MaterialKind.OLIGO,
                        state=molecule("Barcode bead oligo",
                                       (Segment("Bead oligo", FORWARD + CELL_BARCODE + BEAD_N7),)),
                        source=OLIGOS)
    step("barcode", "5. Pair with a barcode bead and label fragments", StepKind.ADAPTER_ATTACHMENT,
         "Capsule-barcoded genomic fragments", (beads, InputRole.STRUCTURAL),
         state=molecule("Inferred barcode-bearing strand interval", BARCODED_INTERVAL))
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
             Scene(), reason="The workbook identifies the primer sequences and the two read "
             "handles. The pre-PCR strand geometry is unresolved.",
         ))
    step("nanopore", "8. Prepare the library for Nanopore sequencing", StepKind.MAGIC,
         "Nanopore library · adapter ends unresolved",
         state=molecule("Reported read interval", READ_INTERVAL), reason=HOLD,
         product_kind=MaterialKind.LIBRARY)
    graph.sequence(current, SequencingPlan(acquired_roles=("Nanopore long read",), limitation=HOLD))
    graph.declare_reviewed_scope(tuple(graph.steps), METHODS)
    graph.declare_reviewed_scope(("sample", "phi29", "pyrophosphatase"), METHODS)
    graph.declare_reviewed_scope(
        ("tn5_adapters", "tn5", "bead_oligo", "forward", "reverse", "nanopore_product"), OLIGOS,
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
        '<p>The drawings follow a local DNA interval. The N7-bearing strand, '
        'barcode-bearing copy and PCR duplex are inferred from the oligo table and '
        'workflow. The precise pre-PCR contacts and opposite-strand ends remain unresolved. '
        'The genomic insert is compressed.</p>',
        workflow_panel(route, caption="CAP-seq molecular workflow from tagmentation"),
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
    check("tagmented N7 presents the bead-primer overlap",
          tagged.strands["molecule"].segs[0].top.startswith(BEAD_N7), True)
    check("pooling preserves the barcode-bearing strand", pooled, barcoded)
    check("the inferred amplicon carries the same barcode as the reported read",
          AMPLICON_INTERVAL[1].feature, BARCODED_INTERVAL[1].feature)
    page = render_page()
    check("every open reaction outputs concrete DNA", placeholder_outputs(page), [])
    check("sequencing readout follows preparation", early_output_views(page), ())
    check("preview pairing", lint_text(page), [])
    check.report()
