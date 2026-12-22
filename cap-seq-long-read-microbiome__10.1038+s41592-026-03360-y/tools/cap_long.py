"""Partial CAP-seq molecular route from the journal Methods, figures and oligo workbook.

The bulk PCR reverse primer is modelled from deposited reads (PRJCA047574): the
published 14-base primer is the 3′ end of an N5xx-format primer that also adds P5
and a per-library i5 index. See 01_cap-long.md, "Read evidence".
"""

from dataclasses import replace
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import illumina as il
import nextera as nx
from chemdraw import (
    Construct, MolecularState, Row, Scene, Segment, complement_segments, feature, panel, revcomp,
    workflow_from_protocol_graph, workflow_panel,
)
from page import caveat, head
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (
    InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceItem, StepKind,
)
from protocol_model import molecule
from seqprimers import read_spec, read_spec_table
from tagmentation import compact_gapped_duplex

PAGE_FILE = "cap-long.html"
TITLE = "CAP-seq (long-read microbiome)"
ARTICLE = "https://doi.org/10.1038/s41592-026-03360-y"
METHODS = "Li et al., Nature Methods (2026), Figure 1, Extended Data Fig. 1 and CAP-seq procedure Methods"
OLIGOS = "Li et al., Nature Methods (2026), Supplementary Table 1, Primers_&_sequences"
PROTOCOL = "https://doi.org/10.17504/protocols.io.yxmvm8rp6g3p/v1"
ABCLONAL = "https://img.abclonal.com/abclonal-manage/Datasheet/NGS/RK20239.pdf"
READS = "NGDC PRJCA047574 reads (CRR2207647, CRR2205494), sampled read ends"
CHTD = "https://nanoporetech.com/document/chemistry-technical-document#adapter-sequences"
NATIVE_PAGE = "../oxford-nanopore-native-barcoding-v14/native-barcoding-v14.html"
CAPSULE_PAPERS = ("Li et al., Adv Sci (2022) doi:10.1002/advs.202203652 and Du et al., "
                  "Anal Chem (2025) doi:10.1021/acs.analchem.5c05488")
HOLD = ("Random-hexamer MDA priming is assumed; no source names the primer. Which i5 index "
        "and which native barcode each library used is not published; neither changes how "
        "the method works.")
# CHTD_500 v1 rev AV section 14/15: Native Adapter top strand and native-barcode flanks.
NATIVE_ADAPTER_TOP = "CCTGTACTTCGTTCAGTTACGTATTGCT"
NB_FLANK_LEFT, NB_FLANK_RIGHT = "AAGGTTAA", "CAGCACCT"
# i5 bases read between P5 and the N5 handle, in primer orientation, per sampled run.
OBSERVED_I5 = {
    "CRR2207647 (FMT-1 before FMT, run 1)": "CTAAGCCT",
    "CRR2205494 (five-pool replicate 1)": "TAGATCGC",
}

N7 = "GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG"
N5 = "CTGTCTCTTATACACATCTGACGCTGCCGACGA"
FORWARD = "CTACACGACGCTCTTCCGATCT"
REVERSE = "TCGTCGGCAGCGTC"
CELL_BARCODE = "NNNNNNNACAGNNNNNNNGTCANNNNNNN"
BEAD_N7 = "GTCTCGTGGGCTCGG"
BARCODE = feature("cap_cell", "cell_barcode", "combinatorial")
I5 = feature("cap_i5", "sample_index", "unknown",
             note="Per-library i5 index observed in reads; the paper does not report it.")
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
# The read-observed outer end added by the N5xx-format reverse primer (read orientation).
P5_END = (
    Segment("i5 index", "J" * 8, "cbc", placeholder=True, inferred=True, feature=I5),
    Segment("P5", il.P5_RC, "p5", inferred=True),
)
LIBRARY_INTERVAL = (*READ_INTERVAL, *P5_END)
NATIVE_BARCODE = feature("native_barcode", "sample_index", "whitelist",
                         whitelist="Oxford Nanopore NB01–NB24 published barcode set",
                         note="Which barcode each library used is not published.")
# One ligated end of the Nanopore library (CHTD_500 v1 rev AV sections 14-15). The
# junction register between adapter, barcode flanks and amplicon is inferred.
NANOPORE_END = (
    Segment("Native Adapter", NATIVE_ADAPTER_TOP, "r2", inferred=True),
    Segment("Barcode flank", NB_FLANK_LEFT, "r2", inferred=True),
    Segment("Native barcode (one of NB01–NB24)", "J" * 24, "cbc", placeholder=True,
            inferred=True, feature=NATIVE_BARCODE),
    Segment("Barcode flank ", NB_FLANK_RIGHT, "r2", inferred=True),
)
NANOPORE_INTERVAL = (*NANOPORE_END, *LIBRARY_INTERVAL)
READ = read_spec(
    "Sequencing output", None, "Inline cell barcode and genomic fragment", "extract_then_include"
)
# Published as TCGTCGGCAGCGTC; reads show the P5 and i5 tail of an N5xx-format primer.
REVERSE_PRIMER = Construct((
    Segment("P5", il.P5, "p5", inferred=True),
    Segment("i5 index", "J" * 8, "cbc", placeholder=True, inferred=True, feature=I5),
    Segment("N5 handle", REVERSE, "s5"),
), name="Bulk PCR reverse primer (N5xx format; P5 and i5 inferred from reads)")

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
    lysis = graph.input("lysis_condition", "Lysozyme and lysostaphin, then proteinase K and SDS",
                        MaterialKind.CONDITION)
    step("lyse", "2. Release genomic DNA inside the capsule", StepKind.EXTRACTION,
         "Intracapsular genomic DNA", (lysis, InputRole.CONDITION),
         contents="The shell retains the released genome.")
    phi29 = graph.input("phi29", "Phi29 polymerase", MaterialKind.CATALYST)
    hexamer = graph.input(
        "random_hexamer", "Random hexamer primers (assumed)", MaterialKind.OLIGO,
        state=molecule("Random hexamer", (Segment("Random hexamer", "N" * 6, "insert",
                                                  placeholder=True, inferred=True),)),
        inferred=True, source=PROTOCOL + "; primer not named, random hexamers assumed")
    pyrophosphatase = graph.input("pyrophosphatase", "Inorganic pyrophosphatase", MaterialKind.CATALYST)
    step("amplify", "3. Copy the retained genome by MDA", StepKind.EXTENSION,
         "MDA-amplified genomic DNA in the capsule",
         (hexamer, InputRole.STRUCTURAL), (phi29, InputRole.CATALYST),
         (pyrophosphatase, InputRole.CATALYST),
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
    step("gap_fill", "5a. Fill the gaps and displace Tn5", StepKind.EXTENSION,
         "Gap-filled duplex", (polymerases, InputRole.CATALYST),
         state=Scene.duplex(AMPLICON_INTERVAL[2:], label="Filled duplex (bases inferred)"),
         reason="Extended Data Fig. 1 step 5 shows gap filling and Tn5 displacement before "
                "linear amplification. The base-level ends follow the T50 diagram.")
    beads = graph.input("bead_oligo", "Released barcode-bead primer", MaterialKind.OLIGO,
                        state=molecule(BEAD_PRIMER.name, tuple(BEAD_PRIMER)), source=OLIGOS)
    step("barcode", "5b. Copy the N7 ends from the barcode-bead primer", StepKind.EXTENSION,
         "Capsule-barcoded genomic fragments",
         (beads, InputRole.STRUCTURAL), (polymerases, InputRole.CATALYST),
         state=molecule("Inferred barcoded copy", AMPLICON_INTERVAL))
    step("release", "6. Dissolve the capsules and pool the DNA", StepKind.GENERIC,
         "Released barcoded fragments in bulk",
         state=current.state, changes_molecule=False)
    forward = graph.input("forward", "Bulk PCR forward primer", MaterialKind.OLIGO,
                          state=molecule("Bulk PCR forward primer", (Segment("Forward", FORWARD),)),
                          source=OLIGOS)
    reverse = graph.input("reverse", "Bulk PCR reverse primer (N5xx format)", MaterialKind.OLIGO,
                          state=REVERSE_PRIMER, source=READS)
    step("bulk_pcr", "7. Amplify barcoded fragments in bulk", StepKind.PCR,
         "Amplified barcode-bearing fragments with P5 and i5",
         (forward, InputRole.STRUCTURAL), (reverse, InputRole.STRUCTURAL),
         state=Scene.duplex(tuple(replace(s, inferred=True) for s in LIBRARY_INTERVAL),
                            on="PCR handle", label="Inferred PCR duplex"),
         geometry=StrandPCRGeometry(
             current.state,
             (PCRStrandContact("molecule", "reverse", REVERSE_PRIMER, len(REVERSE)),),
             "The N5 handle at the 3′ end of the primer binds the copied N5 end of the "
             "barcoded strand. The forward primer binds the copy made from that contact.",
         ))
    native = graph.input("native_barcoding", "Oxford Nanopore SQK-NBD114.24 native barcodes "
                         "and Native Adapter", MaterialKind.ADAPTER, source=CHTD)
    step("nanopore", "8. Native-barcode and adapt the library for Nanopore sequencing",
         StepKind.MAGIC, "Nanopore library, barcode end shown",
         (native, InputRole.STRUCTURAL),
         state=molecule("Nanopore library, barcode end", NANOPORE_INTERVAL),
         reason="SQK-NBD114.24 end-prep and ligation follow the vendor protocol (see the "
                "native-barcoding page). Basecalling trimmed the barcode in almost all reads.",
         product_kind=MaterialKind.LIBRARY)
    graph.sequence(current, SequencingPlan(acquired_roles=("Nanopore long read",), limitation=HOLD))
    graph.declare_reviewed_scope(tuple(graph.steps), METHODS)
    graph.declare_reviewed_scope(("sample", "lysis_condition", "phi29", "pyrophosphatase", "tn5", "linear_polymerases"), METHODS)
    graph.declare_reviewed_scope(("random_hexamer",), PROTOCOL + "; " + CAPSULE_PAPERS)
    graph.declare_reviewed_scope(("native_barcoding",), CHTD)
    graph.declare_reviewed_scope(
        ("tn5_adapters", "bead_oligo", "forward"), OLIGOS,
    )
    graph.declare_reviewed_scope(("reverse", "nanopore_product"), READS)
    return graph


def render_page():
    graph = protocol_graph().require_publishable()
    route = workflow_from_protocol_graph(
        graph, "nanopore_product", stop_steps=frozenset({"amplify"}),
    )
    return "\n".join((
        head(TITLE),
        f'<main class="wrap" data-protocol-complete="true" '
        f'data-check-reaction-output-sequence="true"><h1>{TITLE}</h1>',
        caveat("Source-limited preview based on the published Methods, Extended Data Fig. 1 "
               "and detailed protocol. The oligo workbook supplies the cell-barcode end. "
               "The P5 and i5 end is inferred from deposited reads, and the Nanopore end "
               "follows the Oxford Nanopore Chemistry Technical Document. " + HOLD),
        '<p>CAP-seq gives the genomic fragments from one microbial compartment a shared '
        'barcode, so their long reads can be grouped after the capsules are pooled.</p>',
        '<h2 id="step-by-step-protocol">Step-by-step protocol</h2>',
        '<details><summary>1–3. Encapsulation, lysis and genome amplification (MDA)</summary>'
        '<ol><li>Enclose microbial cells in permeable hydrogel capsules.</li>'
        '<li>Lyse the cells and retain the released genomes inside the capsules.</li>'
        '<li>Copy the genomic DNA by multiple displacement amplification using Phi29 polymerase '
        'and pyrophosphatase. No source names the primer; random hexamers, the usual MDA '
        'primer, are assumed. The lab\u2019s earlier capsule papers do not name it either.</li></ol>'
        '<p>The article and protocol v1 give different dNTP entries for the MDA mix '
        '(20 mM and 2 mM, respectively). The concentration basis remains open. '
        f'<a href="{PROTOCOL}">Protocol v1, steps 31–36</a></p></details>',
        '<p>The tagmentation drawing follows one inferred N7/N5 fragment. '
        'Tn5 leaves a nine-base gap beside each recessed 3′ end. Extended Data Fig. 1 shows '
        'gap filling and Tn5 displacement before the bead primer copies the N7 end. The '
        'base-level ends are inferred from the T50 diagram and the published oligos. '
        'The genomic insert is compressed.</p>',
        '<div class="caveat"><p><b>Source discrepancy: bulk PCR reverse primer.</b> '
        'Supplementary Table 1 and Extended Data Fig. 1 give the reverse primer as '
        '<code>TCGTCGGCAGCGTC</code>. Deposited reads show more at that end: '
        '<code>AATGATACGGCGACCACCGAGATCTACAC</code> (P5), an eight-base index, then '
        '<code>TCGTCGGCAGCGTC</code>. The index differs between libraries (' +
        ", ".join(f"<code>{i5}</code> in {run}" for run, i5 in OBSERVED_I5.items()) +
        '). Only the reverse primer can add this sequence, so the model uses an N5xx-format '
        'primer with the published 14 bases at its 3′ end. Its exact orders are unpublished. '
        'The forward end carries only the published 22-base handle.</p></div>',
        workflow_panel(route, caption="CAP-seq molecular workflow from tagmentation"),
        '<details><summary>How the bead primer binds the copied N7 handle</summary>',
        panel(bead_extension().rows(), caption="Inferred CAP-seq bead-primer contact"),
        f'<p>The tagmented duplex follows the <a href="{ABCLONAL}#page=6">T50 vendor diagram</a> '
        'and uses the two adapter sequences from the CAP-seq workbook.</p></details>',
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        read_spec_table((READ,), "The last drawing shows the workbook’s 5′→3′ read interval "
                        "followed by the read-observed i5 index and P5. "
                        "The 29-base cell barcode includes two fixed four-base linkers. "
                        "Nanopore reads either strand, so the cell barcode is at the start "
                        "of some reads and reverse-complemented at the end of others. "
                        "Basecalling trimmed the Native Adapter and native barcode from "
                        "almost every read."),
        '<details><summary>Nanopore native barcoding</summary>'
        '<p>The pooled amplicons were end-prepared, native-barcoded and adapted with '
        f'SQK-NBD114.24, as on the <a href="{NATIVE_PAGE}">native-barcoding page</a>. '
        f'Adapter and barcode-flank sequences are from the <a href="{CHTD}">Chemistry '
        'Technical Document</a>. Which barcode each library got is not published. '
        'In reads the Native Adapter remnant is usually followed directly by the PCR handle '
        'or by P5. In 5,000 sampled CRR2207647 reads, 119 of 4,612 adapter ends still held '
        'a native barcode (NB15, NB17 or NB16); none of 505 did in CRR2205494.</p></details>',
        '<div class="caveat"><p><b>About half of the reads carry no cell barcode.</b> '
        'In the deposited gut run CRR2207647, 45% of 8.7 million reads have a readable cell '
        'barcode (bascet <code>li2026</code>). Most of the rest are not damaged reads: they '
        'have P5 at both ends and no PCR handle. Tn5 loaded with mixed N7 and N5 adapters '
        'gives N5–N5 fragments in about a quarter of cases. The bead primer never binds '
        'them, but the bulk PCR reverse primer anneals at both ends and amplifies them '
        'exponentially for 16 cycles, while barcoded N7–N5 fragments start from the '
        'linear bead-primer copies. The identical ends of an N5–N5 fragment could fold '
        'into a panhandle that suppresses PCR, but this works only for short fragments: '
        'among reads with P5 at both ends or with the barcode and P5, the share with P5 at both ends rises '
        'from 15–21% below 1 kb to 66% at 2–4 kb and 76% above 4 kb. Size selection '
        'for long reads therefore enriches the unbarcoded product. Tn5 loaded with N7 adapters '
        'only, or a pull-down of bead-primer products before the bulk PCR, would avoid it.</p></div>',
        '<details><summary>Other read-end classes in a deposited run</summary>'
        '<p>The reverse primer alone can amplify fragments that carry the N5 adapter at both '
        'ends, and fragments with N7 at both ends can receive a bead primer at each end. '
        'Read-end classes in 4,418 sampled CRR2207647 reads of at least 600 bases: '
        'cell barcode and P5, 43.8%; P5 at both ends, 28.7%; cell barcode at both ends, 4.8%; '
        'P5 at one end only, 14.9%; cell barcode at one end only, 6.6%; neither, 1.2%. '
        'The authors keep only reads with a complete barcode structure.</p></details>',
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
    check("the inferred reverse primer is an N5xx primer ending in the published 14 bases",
          (REVERSE_PRIMER.top() == nx.n5xx_primer("J" * 8), REVERSE_PRIMER.top().endswith(REVERSE)),
          (True, True))
    check("observed i5 indexes are eight bases", {len(i5) for i5 in OBSERVED_I5.values()}, {8})
    check("cell barcode span including linkers", len(CELL_BARCODE), 29)
    graph = protocol_graph()
    check("graph is publishable", graph.publication_problems(), [])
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
    pcr = graph.materials["bulk_pcr_product"].state
    check("bulk PCR adds P5 and i5 beyond the N5 handle",
          Construct(pcr.strands[next(iter(pcr.strands))].segs).top().endswith(
              nx.S5_RC + "J" * 8 + il.P5_RC), True)
    check("the inferred amplicon carries the same barcode as the reported read",
          AMPLICON_INTERVAL[1].feature, barcoded.strands["molecule"].segs[1].feature)
    page = render_page()
    check("every open reaction outputs concrete DNA", placeholder_outputs(page), [])
    check("sequencing readout follows preparation", early_output_views(page), ())
    check("preview pairing", lint_text(page), [])
    check.report()
