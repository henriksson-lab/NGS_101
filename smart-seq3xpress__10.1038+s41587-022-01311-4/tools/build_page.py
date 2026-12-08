#!/usr/bin/env python3
"""Build the SMART-seq3xpress protocol schematic."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))
from protocol_graph import ProtocolGraph  # noqa: E402

OUT = HERE.parent / "smart-seq3xpress.html"

# The original xpress Methods specify 10-base dual indexes. The protocol's
# attached 384set_Nextera_BC_order.xls supplies complete oligos in two sheets.
# A1 on each sheet is an illustrative pair, not a recovered experimental well.
import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Construct, Segment, Scene, complement_segments, feature, oligo, panel, protocol_graph_panels, revcomp
from page import head, info
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (DetailView, Disposition, Terminal, InputRole, MaterialKind, SequencingPlan, StepKind,
                            AnnotationSlot, SourceClaim, SourceDiscrepancy)
from protocol_views import assemble_page

I5_A1 = "TTGGTACGCG"
I7_A1 = "ATAGGCGCTC"
INDEX_FORWARD = il.P5 + I5_A1 + nx.S5
INDEX_REVERSE = il.P7 + I7_A1 + nx.S7
SEQ_PRIMERS = tuple(sp.NEXTERA[k] for k in ("R1", "I1", "I2", "R2"))
TAG = "ATTGCGCAATG"
DT_HANDLE = "ACGAGCATCAGCAGCATACGA"
TSO_PREFIX = "AGAGACAG"
DT_LENGTH = 30
UMI_RANDOM_LENGTH = 8
SPACER = "WW"
FORWARD_PCR = nx.S5 + nx.ME + TAG
REVERSE_PCR = DT_HANDLE
SOURCE = "Final2022 Methods and author protocol DOI10.17504/protocols.io.yxmvmk1yng3p/v1"
UMI = feature("umi", "umi", "random")
I5 = feature("sample_index_i5", "sample_index", "fixed")
I7 = feature("sample_index_i7", "sample_index", "fixed")


def tso_segments():
    """Final published improved TSO; RNA terminal Gs drawn in DNA alphabet."""
    return [Segment("ME3", TSO_PREFIX, "me"), Segment("5-prime tag", TAG, "r1"),
            Segment("Eight-N UMI region", "N" * UMI_RANDOM_LENGTH, "umi", placeholder=True, feature=UMI),
            Segment("WW spacer / UMI positions 9-10", SPACER, "r1", placeholder=True, feature=UMI),
            Segment("rGrGrG", "GGG", "tso")]


def rt_primer():
    return Construct([Segment("dT handle", DT_HANDLE, "r3"),
                      Segment("dT", "T" * DT_LENGTH),
                      Segment("VN anchor", "VN", placeholder=True)],
                     name="Biotinylated Smartseq3_OligodT30VN")


def switched_cdna(*, amplified=False):
    # The forward primer adds s5 and the rest of ME during amplification;
    # those bases are not already present in the ordered TSO.
    prefix = ([Segment("forward-primer handle", FORWARD_PCR, "s5"),
               *tso_segments()[2:]] if amplified else tso_segments())
    return Construct([*prefix, Segment("transcript", "X" * 32, placeholder=True),
                      Segment("anchor complement", "NB", placeholder=True),
                      Segment("polyA", "A" * DT_LENGTH),
                      Segment("dT handle reverse complement", revcomp(DT_HANDLE), "r3")],
                     name="Amplified xpress cDNA" if amplified else "Template-switched xpress cDNA")


def require_preamp_sites(product, *, reverse_strand=False):
    forward = PCRPrimer("Forward PCR", FORWARD_PCR, anneal_nt=len(FORWARD_PCR))
    reverse = PCRPrimer("Reverse PCR", REVERSE_PCR, anneal_nt=len(REVERSE_PCR))
    primers = (reverse, forward) if reverse_strand else (forward, reverse)
    return PCRGeometry.exact(product, *primers,
        statement="Both full primers face inward on the paired first copies. The preceding "
                  "forward extension contributes the s5/ME overhang.")


def preamp_first_copy():
    sense = switched_cdna()
    template = Construct(complement_segments(sense.segments), name="template-switched antisense cDNA")
    primer = Construct([Segment("forward PCR", FORWARD_PCR, "s5")], name="source forward PCR primer")
    return PrimerExtension(template, primer, len(TSO_PREFIX + TAG),
                           "The printed forward primer has a 19-base 3′ match to the copied TSO "
                           "and adds the remaining s5/mosaic-end arm during the first forward extension.")


def first_copy_pair(extension):
    copied = extension.product()
    sense = switched_cdna(amplified=True)
    if copied.top().upper() != sense.top().upper():
        raise ValueError("Amplified sense strand must preserve the initial forward copy")
    complement = list(extension.template)
    scene = Scene()
    scene.strand("first copy", list(sense), label="first PCR copy with newly added s5/ME arm")
    scene.anneal("first-strand cDNA", complement, to="first copy",
                 pair=("transcript'", "transcript"), label="original template-switched cDNA", mod5="biotin")
    return scene


def ordered_oligos():
    rows = [oligo("Smartseq3_OligodT30VN", rt_primer().segments, mods="/5BiosG/"),
            oligo("Smartseq3xpress_TSO", [*tso_segments()[:-1],
                  Segment("RNA G tail", "rGrGrG", placeholder=True)], mods="/5BiosG/"),
            oligo("Fwd_PCR_primer", [Segment("", FORWARD_PCR[:-3]),
                  Segment("terminal phosphorothioates", "*".join(FORWARD_PCR[-3:]), placeholder=True)]),
            oligo("Rev_PCR_primer", [Segment("", REVERSE_PCR[:-3]),
                  Segment("terminal phosphorothioates", "*".join(REVERSE_PCR[-3:]), placeholder=True)]),
            oligo("Illustrative i5 A1", [Segment("", INDEX_FORWARD)]),
            oligo("Illustrative i7 A1", [Segment("", INDEX_REVERSE)])]
    return "<h2>Adapter and primer sequences</h2><seq>" + "".join(rows) + "</seq>"


def final_library(*, five_prime=True, copied_interval=None):
    middle = ([Segment("5-prime tag", TAG, "r1"),
               Segment("Eight-N UMI region", "N" * UMI_RANDOM_LENGTH, "umi", placeholder=True, feature=UMI),
               Segment("WW spacer / UMI positions 9-10", SPACER, "r1", placeholder=True, feature=UMI),
               Segment("template-switch GGG", "GGG", "tso")]
              if five_prime else [])
    if copied_interval is None:
        copied_interval = (*middle, Segment("cDNA", "X" * 32, placeholder=True))
    library = Construct([
        Segment("P5", il.P5, "p5"),
        Segment("illustrative i5 A1", I5_A1, "cbc", feature=I5),
        Segment("s5", nx.S5, "s5"), Segment("ME", nx.ME, "me"),
        *copied_interval,
        Segment("ME reverse complement", nx.ME_RC, "me"),
        Segment("s7 reverse complement", nx.S7_RC, "s7"),
        Segment("illustrative i7 A1 reverse complement", revcomp(I7_A1), "cbc", feature=I7),
        Segment("P7 reverse complement", il.P7_RC, "p7")],
        name="SMART-seq3xpress " + ("5-prime" if five_prime else "internal") + " library; illustrative A1/A1")
    require_index_sites(library)
    problems = sp.verify(library, SEQ_PRIMERS,
                         required_roles=tuple(p.role for p in SEQ_PRIMERS))
    if problems:
        raise ValueError("; ".join(problems))
    return library


def require_index_sites(library):
    return PCRGeometry.exact(library,
        PCRPrimer("UD_i5_indices A1", INDEX_FORWARD, anneal_nt=len(INDEX_FORWARD)),
        PCRPrimer("UD_i7_indices A1", INDEX_REVERSE, anneal_nt=len(INDEX_REVERSE)),
        statement="Complete original workbook A1 primers match the displayed illustrative 10-base dual-index endpoint.")


def index_pcr(graph, released, polymerase):
    forward = graph.input("index_forward", "Custom i5 A1 primer (illustrative)", MaterialKind.OLIGO,
                          state=Construct([
                              Segment("P5", il.P5, "p5"),
                              Segment("ordered i5 A1", I5_A1, "cbc", feature=I5),
                              Segment("s5", nx.S5, "s5"),
                          ], name="UD_i5_indices A1"))
    reverse = graph.input("index_reverse", "Custom i7 A1 primer (illustrative)", MaterialKind.OLIGO,
                          state=Construct([
                              Segment("P7", il.P7, "p7"),
                              Segment("ordered i7 A1", I7_A1, "cbc", feature=I7),
                              Segment("s7", nx.S7, "s7"),
                          ], name="UD_i7_indices A1"))
    buffer = graph.input("index_pcr_buffer", "Phusion buffer in the indexing PCR mix",
                         MaterialKind.CONDITION)
    dntps = graph.input("index_dntps", "dNTPs in the indexing PCR mix", MaterialKind.MOLECULAR)
    mixture = ((forward, InputRole.STRUCTURAL), (reverse, InputRole.STRUCTURAL),
               (polymerase, InputRole.CATALYST), (buffer, InputRole.CONDITION),
               (dntps, InputRole.STRUCTURAL))
    filled = graph.product("gap_filled", "Extension intermediate before index PCR",
                           MaterialKind.MOLECULAR, state=released.state,
                           chemical_state={
                               "retained interval": "terminal tag and UMI or independent internal cDNA",
                               "distal extension": "exact strand ends remain unresolved",
                           })
    carried = tuple(
        (graph.product("after_extension_" + reagent.id, reagent.label, reagent.kind,
                       state=reagent.state, chemical_state=reagent.chemical_state), role_)
        for reagent, role_ in mixture
    )
    extension_source = "Published PMC9546772, Methods Sequence library preparation, lines 1501–1519"
    graph.react("gap_fill", "Extend at 72 °C for 3 min in the assembled indexing PCR mixture",
                StepKind.EXTENSION, ((released, InputRole.TEMPLATE), *mixture),
                (filled, *(reagent for reagent, _ in carried)), source=extension_source)
    def read_interval(strand):
        # The unresolved tagmented termini bracket the represented retained interval.
        segments = filled.state.strands[strand].segs
        first = 2 if strand == "terminal fragments" else 1
        return segments[first:-1]

    five = final_library(copied_interval=read_interval("terminal fragments"))
    internal = final_library(five_prime=False, copied_interval=read_interval("internal fragments"))
    library = graph.product("indexed_library", "5-prime library, illustrative A1/A1", MaterialKind.LIBRARY, state=five)
    other = graph.product("indexed_internal", "Internal library, illustrative A1/A1", MaterialKind.LIBRARY, state=internal)
    i5_contact = PCRStrandContact("retained terminal s5 complement", carried[0][0].id,
                                  carried[0][0].state, len(nx.S5))
    geometry = StrandPCRGeometry(
        filled.state, (i5_contact,),
        "The workbook A1 i5 primer illustrates the checked contact on the retained reciprocal s5 window. "
        "The A1 member is an example. The opposite transposase-derived end and internal-fragment contacts remain open.",
    )
    graph.react("index_pcr", "Index PCR, 10-base dual indexes (illustrative A1/A1): 95 C 30 s, "
                "12-14x(95 C 10 s, 55 C 30 s, 72 C 30-60 s), 72 C 5 min", StepKind.PCR,
                ((filled, InputRole.TEMPLATE), *carried),
                (library, other), geometry=geometry)
    pooling_source = "Published PMC9546772, Methods Sequence library preparation, extracted lines 1501–1519"
    peer_state = Scene()
    peer_state.strand("other indexed wells", [Segment(
        "Other wells and index members", "[independently indexed well products]", placeholder=True)])
    peers = graph.input("other_indexed_wells", "Indexed products from independently prepared wells",
                        MaterialKind.MOLECULAR, state=peer_state, source=pooling_source,
                        chemical_state={"allocation": "independent PCR wells",
                                        "scope": "Wells and index identities beyond the example are unassigned."})
    pool_view = Scene()
    pool_view.strand("five_prime", list(library.state), label=library.state.name)
    pool_view.strand("internal", list(other.state), label=other.state.name)
    pool_view.strand("other indexed wells", peers.state.strands["other indexed wells"].segs)
    reservoir = graph.product("reservoir_pool", "Indexed library mixture recovered in the reservoir",
                              MaterialKind.MOLECULAR, state=pool_view)
    graph.react("pool_plates", "Spin indexed wells into the pooling reservoir", StepKind.POOL,
                ((library, InputRole.TEMPLATE), (other, InputRole.TEMPLATE),
                 (peers, InputRole.TEMPLATE)), (reservoir,), changes_molecule=False,
                source=pooling_source)
    graph.declare_reviewed_scope((peers.id, "pool_plates"), pooling_source)

    cleanup_source = "Author protocol v1, pp. 28–29, pooled library cleanup (10.17504/protocols.io.yxmvmk1yng3p/v1)"
    beads = graph.input("library_beads", "22% PEG cleanup beads, 0.7:1 beads to sample",
                        MaterialKind.SELECTION, source=cleanup_source)
    bound = graph.product("library_bead_pellet", "Magnet-retained beads carrying the indexed library pool",
                          MaterialKind.MOLECULAR, state=reservoir.state)
    supernatant = graph.product("library_supernatant", "Unbound supernatant", MaterialKind.WASTE)
    graph.react("library_cleanup", "Bind the reservoir pool to PEG beads and collect the beads on a magnet",
                StepKind.CLEANUP, ((reservoir, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (bound, supernatant), changes_molecule=False, source=cleanup_source)
    graph.discard(supernatant, "Removed while the beads remain on the magnet.")

    ethanol = graph.input("library_ethanol", "Fresh 80% ethanol", MaterialKind.SELECTION,
                          source=cleanup_source)
    washed = graph.product("library_washed_beads", "Washed and air-dried beads carrying the indexed pool",
                           MaterialKind.MOLECULAR, state=bound.state)
    washes = graph.product("library_wash_waste", "Removed ethanol washes", MaterialKind.WASTE)
    graph.react("wash_library_beads", "Wash the retained beads twice and air-dry the pellet",
                StepKind.CLEANUP, ((bound, InputRole.TEMPLATE), (ethanol, InputRole.SELECTION)),
                (washed, washes), changes_molecule=False, source=cleanup_source)
    graph.discard(washes, "Removed from the retained bead pellet.")

    water = graph.input("library_elution_water", "40 µL ultrapure water", MaterialKind.SELECTION,
                        source=cleanup_source)
    eluate = graph.product("eluted_library_pool", "Eluted pooled indexed library",
                           MaterialKind.LIBRARY, state=washed.state)
    residual = graph.product("elution_beads", "Separated cleanup beads", MaterialKind.WASTE)
    graph.react("elute_library", "Resuspend the washed beads in water and elute the indexed library pool",
                StepKind.CLEANUP, ((washed, InputRole.TEMPLATE), (water, InputRole.SELECTION)),
                (eluate, residual), changes_molecule=False, source=cleanup_source)
    graph.discard(residual, "Cleanup beads separated from the library eluate.")

    qc_source = "Author protocol v1, step 14, Final Library QC."
    remaining_stock = graph.product("retained_library_stock", "One pooled library retained after QC sampling",
                                    MaterialKind.MOLECULAR, state=eluate.state)
    sizing = graph.product("final_sizing", "Aliquot for Bioanalyzer fragment sizing", MaterialKind.QC,
                           state=eluate.state)
    quantification = graph.product("final_quantification", "Aliquot for Qubit quantification", MaterialKind.QC,
                                   state=eluate.state)
    graph.react("allocate_final_qc", "Reserve sizing and concentration samples from the pooled library",
                StepKind.SPLIT, ((eluate, InputRole.TEMPLATE),),
                (remaining_stock, sizing, quantification), changes_molecule=False, source=qc_source)
    retained_view = remaining_stock.state
    pooled = graph.product(
        "library", "5-prime fragment class in the retained pool", MaterialKind.LIBRARY,
        state=Construct(retained_view.strands["five_prime"].segs, name=five.name))
    pooled_internal = graph.product(
        "internal_library", "Internal fragment class in the retained pool", MaterialKind.LIBRARY,
        state=Construct(retained_view.strands["internal"].segs, name=internal.name))
    retained_peer_view = Scene()
    retained_peer_view.strand("other indexed wells", retained_view.strands["other indexed wells"].segs)
    peer_library_class = graph.product(
        "retained_peer_library_class", "Retained peer-well classes in the same pool",
        MaterialKind.MOLECULAR, state=retained_peer_view)
    graph.react("represent_retained_library_classes", "Identify library classes still present in the same pool",
                StepKind.GENERIC, ((remaining_stock, InputRole.TEMPLATE),),
                (pooled, pooled_internal, peer_library_class), changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(peer_library_class.id, Disposition.UNRESOLVED,
                                 "Co-present library class with unresolved member assignments."))
    size_result = graph.product("final_size_result", "Fragment-size profile and median length",
                                MaterialKind.QC)
    concentration = graph.product("final_concentration", "Pool concentration estimate",
                                   MaterialKind.QC)
    graph.react("inspect_final_sizes", "Measure fragment sizes on an Agilent High Sensitivity DNA chip",
                StepKind.GENERIC, ((sizing, InputRole.TEMPLATE),), (size_result,),
                changes_molecule=False, source=qc_source)
    graph.react("measure_final_concentration", "Quantify the pool with Qubit dsDNA HS or equivalent",
                StepKind.GENERIC, ((quantification, InputRole.TEMPLATE),), (concentration,),
                changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(size_result.id, Disposition.QC, "Study-specific result unassigned."))
    graph.mark_terminal(Terminal(concentration.id, Disposition.QC, "Study-specific result unassigned."))
    graph.declare_reviewed_scope(("allocate_final_qc", "represent_retained_library_classes",
                                  "inspect_final_sizes", "measure_final_concentration"),
                                 qc_source)
    for material, construct in ((pooled, five), (pooled_internal, internal)):
        graph.sequence(material, SequencingPlan(library=construct, primers=SEQ_PRIMERS,
                       acquisition="unspecified",
                       limitation="Published Methods report NextSeq 500 or MGI acquisition. "
                                  "This graph ends at the Illumina-compatible library before any conversion. "
                                  "Experiment-specific read cycles remain unassigned. The published analysis "
                                  "uses zUMIs 2.8.2 or later to recognize 5′ UMI reads by the "
                                  "TSO-derived tag and also analyzes internal reads. "
                                  "The separately benchmarked 10x reads were processed with zUMIs 2.9.3."))


def render_page():
    graph = protocol_graph().require_publishable()
    ordered = ordered_oligos() + info("Terminal phosphorothioate linkages are marked *. Both A1 index oligos come from the author-linked workbook; their pairing is illustrative and does not assign a barcode to a published cell.")
    sequencing, readouts = [], []
    for terminal, heading, read_description in (
        ("library", "5-prime fragments", "The published analysis uses the TSO-derived tag to identify UMI reads."),
        ("internal_library", "Internal fragments", "Internal reads contribute transcript sequence without the TSO-derived UMI tag."),
    ):
        plan = graph.sequencing[terminal]
        readouts.extend([
            "<h3>" + heading + "</h3>", info(read_description),
            sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                                  read_uses=plan.read_uses,
                                  acquisition_unspecified=plan.acquisition_unspecified),
            panel(Scene.duplex(plan.library.segments).rows(), cls="long",
                  caption="Illumina-compatible library with illustrative workbook A1/A1 indexes"),
        ])
        sequencing.append(sp.section(
            plan.library, plan.primers, heading="Sequencing: " + heading, intro=read_description,
            required_roles=plan.required_roles, read_lengths=plan.read_lengths, read_uses=plan.read_uses,
            unplaced_reads=plan.unplaced_reads, acquisition_unspecified=plan.acquisition_unspecified,
            unassigned_roles=plan.unassigned_roles, read_length_basis=plan.read_length_basis,
            show_read_content=False,
        ))
    return assemble_page(graph, [head("SMART-seq3xpress library chemistry"),
        '<div class="wrap" data-protocol-complete="true"><h1>SMART-seq3xpress — full-length single-cell mRNA</h1>',
        info('Defining source: <a href="https://doi.org/10.1038/s41587-022-01311-4">Hagemann-Jensen et al.2022</a>; original <a href="https://doi.org/10.17504/protocols.io.yxmvmk1yng3p/v1">author protocol v1</a>.'),
        '<p class="research-notes"><a href="01_smart-seq3xpress.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Read layout</h2>',
        info("These compatible primer layouts describe the Illumina library before any MGI "
             "conversion. Experiment-specific read cycles remain unassigned."),
        *readouts,
        info("The ordered TSO has eight N positions followed by the two-base WW spacer. "
             "The author protocol extracts all ten positions as the UMI. The molecular "
             "indexes are ten bases, and the published processing example requests eight "
             "index cycles. The actual run mask remains open."),
        "<h2>From the improved TSO to the common library pool</h2>",
        info("The improved WW template-switch oligo introduces the 5′ tag and identifier. "
             "The illustrated SeqAmp copy carries them through pooled library preparation. "
             "Independent internal fragments remain in the output."),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("switched", "mrna"),
            ("amplified", "switched"),
            ("tagmented", "diluted_cdna"),
            ("indexed_library", "tn5_released"),
            ("reservoir_pool", "indexed_library"),
        )),
        '<details><summary>Index processing, SeqAmp primers and pooling discrepancies</summary>',
        AnnotationSlot.INTRO, '</details>',
        '<details><summary>Asymmetric preamplification primer contacts</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '<details><summary>Oligo orders and sequencing-primer diagrams</summary>',
        ordered, *sequencing,
        info("Published Smart-seq analysis used zUMIs 2.8.2 or later. The separately benchmarked 10x reads were processed with zUMIs 2.9.3."),
        info("Index source: author protocol DOI yxmvmk1yng3p/v1, attached 384set_Nextera_BC_order.xls, sheets UD_i5_indices and UD_i7_indices, A1. The workbook defines available oligos; it does not assign this illustrative pair to an experimental well."),
        info("The ordered TSO has eight N positions followed by the two-base WW spacer. The deposited annotation tables call NNNNNNNNWW a ten-position UMI, matching UMI(12-21) after the eleven-base tag in the author protocol. Both regions therefore carry the UMI feature here; only eight positions are fully degenerate N, and WW retains its spacer function."),
        '<details class="sources"><summary>Sources for the declaration</summary><ul>'
        '<li>Final paper Methods: low-volume RT, improved TSO, pre-amplification options, library preparation and sequencing.</li>'
        '<li>Original author protocol v1: modified ordered oligos and linked complete index workbook.</li>'
        '<li>Workbook sheets UD_i5_indices and UD_i7_indices: complete illustrative A1 primers.</li>'
        '</ul></details></details>', "</div>"])


def protocol_graph() -> ProtocolGraph:
    graph = ProtocolGraph("SMART-seq3xpress", authority=SOURCE)
    mrna = graph.input("mrna", "single-cell poly(A) RNA", MaterialKind.MOLECULAR,
        state=Construct([Segment("transcript", "X" * 32, placeholder=True),
                         Segment("polyA", "A" * DT_LENGTH)]), primary=True)
    primer = graph.input("rt_primer", "Biotinylated anchored oligo(dT)30VN", MaterialKind.OLIGO,
                         state=rt_primer())
    enzyme = graph.input("reverse_transcriptase", "Maxima H Minus reverse transcriptase (2 U/uL)", MaterialKind.CATALYST)
    # Final Methods, "Low-volume Smart-seq3 and Smart-seq3xpress library preparation".
    lysis = graph.input("lysis", "Lysis under 3 uL overlay: 0.1% Triton X-100, 5% PEG8000, 0.5 mM dNTP each, "
                        "RNase inhibitor; 72 C 10 min", MaterialKind.CONDITION)
    rt_buffer = graph.input("rt_buffer", "RT mix: 25 mM Tris-HCl pH 8.3, 30 mM NaCl, 0.5 mM GTP, 2.5 mM MgCl2, "
                            "8 mM DTT; 42 C 90 min, 10x(50 C 2 min, 42 C 2 min)", MaterialKind.CONDITION)
    first_scene = Scene()
    first_scene.strand("first cDNA", [*rt_primer(), Segment("copied RNA", "X" * 32, placeholder=True),
                                     Segment("unresolved terminal addition", "X", placeholder=True)],
                       label="Representative un-switched first strand", mod5="biotin")
    first = graph.product("first_strand", "First-strand cDNA before copying the TSO",
                          MaterialKind.MOLECULAR, state=first_scene)
    graph.react("reverse_transcription", "Reverse-transcribe from anchored oligo(dT)", StepKind.REVERSE_TRANSCRIPTION,
                ((mrna, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL), (lysis, InputRole.CONDITION),
                 (rt_buffer, InputRole.CONDITION), (enzyme, InputRole.CATALYST)), (first,))
    tso = graph.input("tso", "Biotinylated improved WW template-switch oligo", MaterialKind.OLIGO,
                      state=Construct(tso_segments()))
    first_copy = preamp_first_copy()
    switched_scene = Scene()
    switched_scene.strand("switched", list(first_copy.template), label=first_copy.template.name, mod5="biotin")
    switched = graph.product("switched", "Template-switched full-length cDNA", MaterialKind.MOLECULAR,
                            state=switched_scene, chemical_state=first_copy.template)
    graph.react("template_switch", "Template-switch using the final published improved TSO", StepKind.TEMPLATE_SWITCHING,
                ((first, InputRole.TEMPLATE), (tso, InputRole.STRUCTURAL), (enzyme, InputRole.CATALYST)), (switched,))
    mix_source = SOURCE + " Published Methods, selected SeqAmp preamplification option."
    preamp_mix = graph.input("preamp_mix", "One dispensed SeqAmp preamplification master mix (0.6 µL per cell)",
                             MaterialKind.MOLECULAR, source=mix_source)
    forward = graph.product("preamp_forward", "Forward PCR primer in the dispensed mix",
                            MaterialKind.OLIGO,
                            state=Construct([Segment("forward PCR", FORWARD_PCR)]))
    reverse = graph.product("preamp_reverse", "Reverse PCR primer in the dispensed mix",
                            MaterialKind.OLIGO,
                            state=Construct([Segment("reverse PCR", REVERSE_PCR)]))
    polymerase = graph.product("preamp_polymerase", "SeqAmp polymerase, 0.025 U/µL in the dispensed mix",
                               MaterialKind.CATALYST)
    graph.react("preamp_mix_components", "Identify the co-present SeqAmp mix components",
                StepKind.GENERIC, ((preamp_mix, InputRole.TEMPLATE),),
                (forward, reverse, polymerase), changes_molecule=False, source=mix_source)
    graph.declare_reviewed_scope((preamp_mix.id, "preamp_mix_components"), mix_source)
    copied = graph.product("preamp_first_copy", "First forward copy paired with the original cDNA",
                           MaterialKind.MOLECULAR, state=first_copy_pair(first_copy).rows(),
                           chemical_state=first_copy.product())
    graph.react("preamp_first_extension", "Make the forward-primer copy in the pre-amplification mix",
                StepKind.EXTENSION,
                ((switched, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (copied,), geometry=first_copy)
    forward_strand = copied.chemical_state
    reverse_copy = PrimerExtension(forward_strand, reverse.state, len(REVERSE_PCR),
                                   "The reverse primer occupies the newly copied dT-primer handle.")
    opposite = reverse_copy.product("Reverse copy with the full forward-primer arm")
    paired_view = Scene()
    paired_view.strand("forward copy", list(forward_strand))
    paired_view.anneal("reverse copy", list(opposite), to="forward copy",
                       pair=(opposite.segments[-1].name, forward_strand.segments[0].name))
    paired = graph.product("preamp_paired_copy", "Representative duplex with both full PCR handles",
                           MaterialKind.MOLECULAR, state=paired_view,
                           chemical_state=opposite)
    graph.react("preamp_reverse_extension", "Copy the new forward strand with the reverse primer",
                StepKind.EXTENSION, ((copied, InputRole.TEMPLATE),
                (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (paired,), geometry=reverse_copy, source=SOURCE)
    graph.declare_reviewed_scope(("preamp_reverse_extension",), SOURCE)
    preamp_geometry = require_preamp_sites(paired.chemical_state, reverse_strand=True)
    preamp = switched_cdna(amplified=True)
    if preamp.top().upper() != revcomp(paired.chemical_state.top()).upper():
        raise ValueError("The first paired copy and expected preamplification product disagree")
    amplified = graph.product("amplified", "Amplified cDNA including the forward-primer s5/ME overhang",
                              MaterialKind.MOLECULAR, state=preamp)
    graph.react("preamp", "Pre-amplify in the same SeqAmp mixture with the asymmetric primer pair (6–18 cycles)",
                StepKind.PCR,
                ((paired, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)), (amplified,),
                geometry=preamp_geometry)
    graph.annotate(DetailView("preamp", "Asymmetric pre-amplification primer binding",
                              preamp_geometry.statement, state=preamp_geometry))
    diluted_stock = graph.product("diluted_well", "Pre-amplified cDNA diluted in its source well",
                                   MaterialKind.MOLECULAR, state=preamp)
    water = graph.input("dilution_water", "9 µL water added per well", MaterialKind.CONDITION)
    graph.react("dilute", "Dilute the pre-amplified cDNA in the well", StepKind.GENERIC,
                ((amplified, InputRole.TEMPLATE), (water, InputRole.CONDITION)),
                (diluted_stock,), changes_molecule=False)
    diluted = graph.product("diluted_cdna", "1 µL of diluted cDNA transferred to tagmentation",
                            MaterialKind.MOLECULAR, state=preamp)
    remainder = graph.product("cdna_remainder", "Diluted cDNA remaining in the pre-amplification well",
                              MaterialKind.MOLECULAR, state=preamp)
    transfer = graph.input("cdna_transfer_volume", "1 µL per diluted well", MaterialKind.CONDITION)
    graph.react("sample_diluted_cdna", "Transfer 1 µL of diluted cDNA into tagmentation",
                StepKind.SAMPLING, ((diluted_stock, InputRole.TEMPLATE), (transfer, InputRole.CONDITION)),
                (diluted, remainder),
                changes_molecule=False)
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 "Untransferred well stock. The Methods do not assign its later fate."))
    stock = graph.input("loaded_tn5_stock", "Commercial ATM or TDE1 loaded transposome",
                        MaterialKind.MOLECULAR)
    transposome = graph.product("transposome", "Adapter contribution of the selected stock", MaterialKind.ADAPTER)
    tn5 = graph.product("tn5", "Catalytic contribution of the same stock", MaterialKind.CATALYST)
    graph.react("loaded_tn5_roles", "Identify the adapter and catalyst roles of the transposome",
                StepKind.GENERIC, ((stock, InputRole.TEMPLATE),), (transposome, tn5),
                changes_molecule=False)
    td = graph.input("td_buffer", "1x tagmentation buffer: 10 mM Tris pH 7.5, 5 mM MgCl2, 5% DMF; 55 C 10 min",
                     MaterialKind.CONDITION)
    tagged_state = Scene()
    amplified_interval = Construct(diluted.state.segments).slice(
        "Eight-N UMI region", "transcript")
    end_a = Segment("unresolved end A", "[native end A]", placeholder=True, inferred=True)
    end_b = Segment("unresolved end B", "[native end B]", placeholder=True, inferred=True)
    (preamp_handle,) = diluted.state.slice("forward-primer handle", "forward-primer handle").segments
    inherited_tag = preamp_handle.top[-len(TAG):]
    if inherited_tag != TAG:
        raise ValueError("The amplified forward-primer handle must end in the retained 5′ tag.")
    tag = Segment("5-prime tag", inherited_tag, "r1")
    if not preamp_handle.top.startswith(nx.S5 + nx.ME):
        raise ValueError("The tag-retaining precursor must preserve the printed s5/ME prefix.")
    s5 = Segment("Inherited forward-primer s5", preamp_handle.top[:len(nx.S5)])
    me = Segment("Inherited forward-primer ME", preamp_handle.top[len(nx.S5):-len(TAG)])
    tagged_state.strand(
        "terminal fragments", [s5, me, tag, *amplified_interval, end_b],
        label="Representative 5′ tag-retaining fragment",
    )
    me_complement, s5_complement = complement_segments((s5, me))
    tagged_state.anneal("retained terminal s5 complement", (me_complement, s5_complement),
                        to="terminal fragments", pair=(s5_complement.name, s5.name),
                        label="INFERRED — reciprocal s5 window at the retained preamp-derived end")
    tagged_state.strand(
        "internal fragments", [end_a, amplified_interval.segments[-1], end_b],
        label="Independent internal fragment without the tag",
    )
    tagged = graph.product("tagmented", "Tagmented cDNA fragments; exact end geometry unassigned",
                           MaterialKind.MOLECULAR, state=tagged_state)
    other = graph.product("tagment_waste", "Other tagmentation products present in the same well", MaterialKind.MOLECULAR)
    graph.react("tagment", "Tagment amplified cDNA using the commercial Nextera option", StepKind.TAGMENTATION,
                ((diluted, InputRole.TEMPLATE), (transposome, InputRole.STRUCTURAL), (td, InputRole.CONDITION),
                 (tn5, InputRole.CATALYST)), (tagged, other))
    sds = graph.input("sds", "0.5 uL 0.2% SDS per well", MaterialKind.CONDITION)
    released = graph.product("tn5_released", "Tn5-stripped well contents; exact end geometry unassigned",
                             MaterialKind.MOLECULAR, state=tagged.state)
    graph.react("strip_tn5", "Stop tagmentation and strip Tn5 with SDS", StepKind.DEPROTEINIZATION,
                ((tagged, InputRole.TEMPLATE), (other, InputRole.TEMPLATE), (sds, InputRole.CONDITION)), (released,), changes_molecule=False)
    index_polymerase = graph.input("index_polymerase", "Phusion DNA polymerase, 0.01 U/uL in the index-PCR mix", MaterialKind.CATALYST)
    index_pcr(graph, released, index_polymerase)
    graph.declare_reviewed_scope(("mrna", "rt_primer", "reverse_transcriptase", "reverse_transcription",
        "tso", "template_switch", "preamp_forward", "preamp_reverse", "preamp_polymerase", "preamp_first_extension", "preamp",
        "loaded_tn5_stock", "loaded_tn5_roles", "transposome", "tn5", "tagment", "gap_fill", "index_forward", "index_reverse",
        "index_polymerase", "index_pcr_buffer", "index_dntps", "index_pcr", "library", "internal_library", "lysis", "rt_buffer",
        "diluted_cdna", "cdna_remainder", "dilution_water", "dilute", "cdna_transfer_volume", "sample_diluted_cdna", "td_buffer", "sds", "tn5_released", "strip_tn5",
        "indexed_library", "indexed_internal", "library_beads", "library_cleanup", "library_bead_pellet",
        "library_ethanol", "wash_library_beads", "library_washed_beads", "library_elution_water",
        "elute_library"), SOURCE)
    graph.annotate(SourceDiscrepancy(
        "pool_plates", "Pooling centrifuge pulse",
        (SourceClaim("Final paper Methods, sequence library preparation",
                     "The reservoir pooling pulse reaches approximately 200 × g."),
         SourceClaim("Author protocol v1, pp. 27–28, spin-out pooling",
                     "The centrifuge pulse is capped at 100 × g.")),
        "The schematic shows a gentle spin-out without specifying the acceleration.",
        "Both versions describe transfer of the indexed wells into a common reservoir.",
        "The source values differ and the selected diagram does not assign a study-specific setting."))
    graph.annotate(SourceDiscrepancy(
        "index_pcr", "Index length and the published processing example",
        (SourceClaim("Author protocol v1, p33, bcl2fastq example",
                     "The example uses Y150N,I8,I8,Y150N, selecting eight cycles from each index read."),
         SourceClaim("Author protocol v1, p34, configuration; final paper library-preparation Methods; linked order workbook",
                     "The configuration requests BC(1-10) from both index files; the article specifies ten-base dual indexes and the workbook supplies ten-base index primers.")),
        "The molecular endpoint uses source-known ten-base indexes, with A1/A1 explicitly illustrative; no run mask is selected.",
        "Complete ordered primers and the final article independently support the ten-base molecular architecture.",
        "The eight-cycle example does not supply ten index bases for its adjacent configuration. The sources do not establish which example or run mask applied to every experiment; the page does not silently repair the command."))
    graph.annotate(SourceDiscrepancy(
        "preamp", "SeqAmp primer concentrations",
        (SourceClaim("Final paper Methods, SeqAmp paragraph",
                     "PCR mastermix contains '0.5 uM/1 uM Smartseq3 forward and reverse primer'."),
         SourceClaim("Author protocol v1, step 9 PCR table (p14)",
                     "Forward and reverse primers are each listed at 0.5 uM reaction concentration.")),
        "The graph names the asymmetric primer pair and does not select a concentration.",
        "Both sources agree on primer identity, SeqAmp polymerase at 0.025 U/uL and a 0.6 uL mix.",
        "The article's '0.5 uM/1 uM' may denote forward/reverse values or tested alternatives; the sources do not establish which concentration each experiment used."))
    return graph.require_publishable()


def main() -> None:
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
