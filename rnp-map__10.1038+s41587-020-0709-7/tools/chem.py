"""Private RNP-MaP preview of the mammalian cDNA-to-library handoff."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from chemdraw import (Construct, Scene, Segment, complement_segments, feature,
                      workflow_from_protocol_graph, workflow_panel)
import nextera as nx
from illumina import P5, P7
from chemdraw import revcomp
from page import head, info
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (AnnotationSlot, Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, SourceCoverage, SourceItem, StepKind, Terminal)
import seqprimers as sp
from tagmentation import compact_gapped_duplex
from protocol_model import molecule, role

PAGE_FILE = "rnp-map.html"
SOURCE = ("Weidmann et al., doi:10.1038/s41587-020-0709-7, Methods, "
          "Second-strand synthesis, fragmentation and amplification of long RNA MaP libraries")


# Standard Nextera XT chemistry (2026-12-20 standard-chemistry rule): the transferred
# S5/S7 adapter handles, the mosaic end and the N5xx/N7xx index-primer layout are drawn
# from lib/nextera.py and marked inferred. The study names the kit, not its index members.
INDEX_LENGTH = 8
I5 = feature("rnpmap.i5", "sample_index", "unknown",
             note="Nextera XT i5 index; the study does not report the member.")
I7 = feature("rnpmap.i7", "sample_index", "unknown",
             note="Nextera XT i7 index; the study does not report the member.")
INSERT = Segment("cDNA insert", "N" * 18, "insert", placeholder=True)
STAGGER = Segment("Duplicated target bases", "N" * nx.TAGMENTATION_GAP, "insert", placeholder=True)


def _arm(which):
    handle = nx.S5 if which == "s5" else nx.S7
    return (Segment(f"{which.upper()} handle", handle, which, inferred=True),
            Segment("Mosaic end", nx.ME, "me", inferred=True))


def tagmented_duplex():
    """One cDNA fragment carrying an S5 and an S7 transferred adapter."""
    reverse_insert, = complement_segments((INSERT,))
    scene = Scene()
    scene.strand("s5_strand", (*_arm("s5"), STAGGER, INSERT), label="INFERRED — S5-tagged strand")
    scene.anneal("s7_strand", (*_arm("s7"), STAGGER, reverse_insert), to="s5_strand",
                 pair=(reverse_insert.name, INSERT.name), label="INFERRED — S7-tagged strand")
    for short, host in (("s5_partner", "s5_strand"), ("s7_partner", "s7_strand")):
        me = Segment("ME complement", nx.ME_RC, "me", inferred=True)
        scene.anneal(short, (me,), to=host, pair=(me.name, "Mosaic end"), label="", mod5="P")
    return compact_gapped_duplex(scene, top="s5_strand", bottom="s7_strand",
                                 left_short="s5_partner", right_short="s7_partner",
                                 gap_nt=nx.TAGMENTATION_GAP)


def filled_fragment():
    """The tagged fragment after each recessed 3′ end copies the opposite adapter."""
    top = tagmented_duplex().strands["s5_strand"].segs
    bottom = tagmented_duplex().strands["s7_strand"].segs
    return Construct((*top, *complement_segments(bottom[:3])),
                     name="INFERRED gap-filled tagged cDNA fragment")


def index_primers():
    i5 = Construct((Segment("P5", P5, "p5", inferred=True),
                    Segment("i5 index", "N" * INDEX_LENGTH, "cbc", placeholder=True, feature=I5),
                    Segment("S5 entry", nx.S5, "s5", inferred=True)),
                   name="Nextera XT i5 index primer")
    i7 = Construct((Segment("P7", P7, "p7", inferred=True),
                    Segment("i7 index", "N" * INDEX_LENGTH, "cbc", placeholder=True, feature=I7),
                    Segment("S7 entry", nx.S7, "s7", inferred=True)),
                   name="Nextera XT i7 index primer")
    if i5.top() != nx.n5xx_primer("N" * INDEX_LENGTH) or i7.top() != nx.n7xx_primer("N" * INDEX_LENGTH):
        raise ValueError("Index primers must follow the standard Nextera XT layout")
    return i5, i7


def indexed_library():
    i5, i7 = index_primers()
    return Construct((*i5.segments[:2], *filled_fragment().segments,
                      Segment("i7 index complement", "N" * INDEX_LENGTH, "cbc", placeholder=True,
                              feature=I7, inferred=True),
                      Segment("P7 complement", revcomp(P7), "p7", inferred=True)),
                     name="INFERRED indexed RNP-MaP cytoplasmic library")


def protocol_graph():
    graph = ProtocolGraph("RNP-MaP", authority=SOURCE, representation="published_instance")
    exchange_source = ('Weidmann et al. published RNP-MaP Methods, MaP reverse transcription '
                       'and Second-strand synthesis')
    rt = graph.input("random_rt_preparation", "Randomly primed MaP RT products from cytoplasmic RNA",
                     MaterialKind.MOLECULAR, primary=True, source=exchange_source,
                     state=molecule("First-strand cDNA preparation",
                                    (role("randomly primed cDNA in the RT reaction"),)))
    heat = graph.input("map_rt_heat", "70 °C for 10 minutes", MaterialKind.CONDITION,
                       source=exchange_source)
    stopped = graph.product("heat_stopped_cdna", "Heat-inactivated MaP RT preparation",
                            MaterialKind.MOLECULAR, state=rt.state)
    graph.react("stop_rt", "Heat-inactivate the MaP reverse transcriptase",
                StepKind.THERMAL_TREATMENT, ((rt,InputRole.TEMPLATE),(heat,InputRole.CONDITION)),
                (stopped,), source=exchange_source)
    column = graph.input("map_rt_exchange_column", "Illustra G-50 MicroSpin column",
                         MaterialKind.SELECTION, source=exchange_source)
    te = graph.input("map_rt_te", "TE buffer, 10 mM Tris-HCl pH 8.0 and 1 mM EDTA",
                     MaterialKind.CONDITION, source=exchange_source)
    first = graph.product("buffer_exchanged_cdna", "TE-exchanged MaP RT products",
                          MaterialKind.MOLECULAR, state=rt.state)
    remainder = graph.product("map_exchange_remainder", "Other column fractions",
                              MaterialKind.MOLECULAR)
    graph.react("exchange_map_rt", "Buffer-exchange the reverse-transcription product into TE",
                StepKind.CLEANUP, ((stopped,InputRole.TEMPLATE),(column,InputRole.SELECTION),
                                   (te,InputRole.CONDITION)), (first,remainder),
                source=exchange_source)
    graph.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,
                                 "Column components outside the recovered cDNA remain unassigned."))
    graph.declare_reviewed_scope((rt.id,heat.id,"stop_rt",column.id,te.id,"exchange_map_rt"),exchange_source)
    water = graph.input("cdna_dilution_water", "Nuclease-free water", MaterialKind.CONDITION)
    diluted = graph.product("diluted_cdna", "Buffer-exchanged cDNA diluted to 68 µL",
                            MaterialKind.MOLECULAR, state=first.state)
    graph.react("dilute_cdna", "Dilute the cDNA before adding the second-strand reagents",
                StepKind.GENERIC, ((first, InputRole.TEMPLATE), (water, InputRole.CONDITION)),
                (diluted,), changes_molecule=False)
    enzymes = graph.input("second_strand_mix", "NEBNext Second Strand Synthesis Enzyme Mix", MaterialKind.CATALYST)
    buffer = graph.input("second_strand_buffer", "Second Strand Synthesis Reaction Buffer", MaterialKind.CONDITION)
    second_strand_hold = graph.input("second_strand_hold", "16 °C for 2.5 h",
                                     MaterialKind.CONDITION, source=SOURCE)
    duplex_state = Scene.duplex(
        (Segment("Unassigned cDNA insert", "X" * 24, placeholder=True),),
        label="Representative duplex in the second-strand reaction",
    )
    duplex = graph.product("duplex_cdna", "Second-strand synthesis products", MaterialKind.MOLECULAR,
                           state=duplex_state)
    graph.react("second_strand", "Convert buffer-exchanged cDNA to double-stranded DNA", StepKind.EXTENSION,
                ((diluted, InputRole.TEMPLATE), (enzymes, InputRole.CATALYST), (buffer, InputRole.CONDITION),
                 (second_strand_hold, InputRole.CONDITION)),
                (duplex,))
    beads = graph.input("spri", "0.8× SPRI favoring longer duplex products", MaterialKind.SELECTION)
    elution = graph.input("duplex_elution", "15 µL nuclease-free water for duplex recovery",
                          MaterialKind.CONDITION, source=SOURCE)
    recovered = graph.product(
        "recovered_duplex", "Eluted dsDNA used for cytoplasmic-library fragmentation", MaterialKind.MOLECULAR,
        state=duplex_state,
    )
    separated = graph.product("cleanup_remainder", "Physically separated SPRI fraction", MaterialKind.WASTE)
    graph.react("recover_duplex", "Recover the longer-enriched duplex fraction", StepKind.CLEANUP,
                ((duplex, InputRole.TEMPLATE), (beads, InputRole.SELECTION),
                 (elution, InputRole.CONDITION)), (recovered, separated))
    graph.discard(separated, "The selected eluate proceeds. Fractional recovery and depletion are unquantified.")
    selected = graph.product("selected_duplex", "Selected cytoplasmic dsDNA aliquot for tagmentation",
                             MaterialKind.MOLECULAR, state=recovered.state)
    rest = graph.product("duplex_remainder", "Recovered DNA outside the selected aliquot",
                         MaterialKind.MOLECULAR, state=recovered.state)
    amount = graph.input("tagment_input_amount", "5 µL of 0.2 ng/µL dsDNA", MaterialKind.CONDITION,
                         source=SOURCE)
    graph.react("allocate_duplex", "Select the reported dsDNA aliquot",
                StepKind.SPLIT, ((recovered, InputRole.TEMPLATE), (amount, InputRole.CONDITION)),
                (selected, rest))
    graph.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED, "Remainder stays outside this library."))
    tagment_mix = graph.input("tagment_mix", "5 µL of study Amplicon Tagment Mix", MaterialKind.MOLECULAR)
    atm = graph.product("atm", "Transposase in the Amplicon Tagment Mix", MaterialKind.CATALYST)
    loaded = graph.product("loaded_adapters", "Loaded adaptor role of the same reagent",
                           MaterialKind.ADAPTER)
    graph.react("tagment_mix_roles", "Show the enzyme and adapter roles of the same loaded stock",
                StepKind.GENERIC, ((tagment_mix, InputRole.TEMPLATE),), (atm, loaded),
                changes_molecule=False)
    tagment_buffer = graph.input("tagment_buffer", "10 µL of Tagment DNA Buffer", MaterialKind.CONDITION)
    tagment_temperature = graph.input('tagment_temperature', '55 °C for 5 minutes',
                                       MaterialKind.CONDITION, source=SOURCE)
    graph.declare_reviewed_scope((tagment_temperature.id,), SOURCE)
    tagged = graph.product("tagged_dna", "Tagged cDNA fragments and reaction companions",
                           MaterialKind.MOLECULAR, state=tagmented_duplex(), inferred=True)
    graph.react("tagment", "INFERRED — Nextera XT adapters are joined to both ends of a cDNA fragment",
                StepKind.TAGMENTATION,
                ((selected, InputRole.TEMPLATE), (atm, InputRole.CATALYST),
                 (loaded, InputRole.STRUCTURAL), (tagment_buffer, InputRole.CONDITION),
                 (tagment_temperature, InputRole.CONDITION)), (tagged,))
    cooling = graph.input("tagment_cooling", "Cool the whole tagmentation reaction to 10 °C",
                          MaterialKind.CONDITION, source=SOURCE)
    cooled = graph.product("cooled_tagged_dna", "Cooled tagmentation mixture",
                           MaterialKind.MOLECULAR, state=tagged.state)
    graph.react("cool_tagmentation", "Cool to the reported neutralization temperature",
                StepKind.GENERIC,
                ((tagged, InputRole.TEMPLATE), (cooling, InputRole.CONDITION)),
                (cooled,), changes_molecule=False, source=SOURCE)
    nt_buffer = graph.input("nt_buffer", "Nextera XT Neutralize Tagment Buffer", MaterialKind.CONDITION)
    nt_hold = graph.input("nt_hold", "Five-minute neutralization hold at 23 °C",
                          MaterialKind.CONDITION, source=SOURCE)
    neutralized = graph.product("neutralized_dna", "Whole neutralized tagmentation mixture",
                                MaterialKind.MOLECULAR, state=tagged.state)
    graph.react("neutralize", "Neutralize tagmentation before PCR", StepKind.QUENCHING,
                ((cooled, InputRole.TEMPLATE), (nt_buffer, InputRole.CONDITION),
                 (nt_hold, InputRole.CONDITION)), (neutralized,),
                changes_molecule=False)
    i5_order, i7_order = index_primers()
    master = graph.input("pcr_master", "Nextera PCR Master Mix", MaterialKind.CATALYST)
    fwd = graph.input("forward_index", "INFERRED — Nextera XT i5 index primer (member not reported)",
                      MaterialKind.OLIGO, state=i5_order, inferred=True)
    rev = graph.input("reverse_index", "INFERRED — Nextera XT i7 index primer (member not reported)",
                      MaterialKind.OLIGO, state=i7_order, inferred=True)
    index_reagents = ((master, InputRole.CATALYST), (fwd, InputRole.STRUCTURAL),
                      (rev, InputRole.STRUCTURAL))
    extended = graph.product("initial_extension_dna", "Gap-filled tagged fragments in the PCR mixture",
                             MaterialKind.MOLECULAR, state=filled_fragment(), inferred=True)
    carried_reagents = tuple(
        (graph.product(reagent.id + "_carried", reagent.label + " carried in the same PCR mixture",
                       reagent.kind, state=reagent.state), role)
        for reagent, role in index_reagents
    )
    initial_hold = graph.input("initial_extension_hold", "72 °C for 3 minutes",
                               MaterialKind.CONDITION, source=SOURCE)
    indexing_program = graph.input(
        "indexing_program",
        "95 °C for 30 s; 12 cycles of 95 °C for 10 s, 55 °C for 30 s and 72 °C for 30 s; 72 °C for 5 min",
        MaterialKind.CONDITION, source=SOURCE)
    graph.declare_reviewed_scope((initial_hold.id, indexing_program.id), SOURCE)
    graph.react("initial_extension", "INFERRED — fill the nine-base gaps and copy each adapter",
                StepKind.EXTENSION, ((neutralized, InputRole.TEMPLATE), *index_reagents, (initial_hold, InputRole.CONDITION)),
                (extended, *(reagent for reagent, _ in carried_reagents)), source=SOURCE)
    amplified = graph.product("indexed_dna", "Indexed DNA and PCR companions",
                              MaterialKind.MOLECULAR, state=indexed_library(), inferred=True)
    graph.react("pcr", "INFERRED — index PCR adds P5/i5 and i7/P7 to the adapter ends",
                StepKind.PCR, ((extended, InputRole.TEMPLATE), *carried_reagents, (indexing_program, InputRole.CONDITION)),
                (amplified,), geometry=PCRGeometry.exact(
                    extended.state, PCRPrimer("Nextera XT i5 index primer", i5_order.top(), len(nx.S5), inferred=True),
                    PCRPrimer("Nextera XT i7 index primer", i7_order.top(), len(nx.S7), inferred=True),
                    statement="Standard Nextera XT index primers prime on the S5 and S7 adapter "
                              "handles. The study does not report which index members it used."))
    final_beads = graph.input("final_beads", "0.65× SPRI cleanup; elute in 15 µL water", MaterialKind.CONDITION, source=SOURCE)
    clean_library = graph.product("library", "Recovered indexed cytoplasmic library",
                                  MaterialKind.LIBRARY, state=amplified.state)
    excluded = graph.product("excluded", "Excluded SPRI material", MaterialKind.WASTE)
    graph.react("library_cleanup", "Recover amplified indexed DNA",
                StepKind.CLEANUP, ((amplified, InputRole.TEMPLATE),
                                   (final_beads, InputRole.CONDITION)), (clean_library, excluded))
    graph.discard(excluded, "Excluded by the study cleanup.")
    qc = graph.product('sizing_aliquot', 'Analytical indexed DNA allocation',
                       MaterialKind.QC, state=clean_library.state)
    production = graph.product('sequencing_library', 'Indexed cytoplasmic library retained for MiSeq',
                               MaterialKind.LIBRARY, state=clean_library.state)
    graph.react('allocate_sizing', 'Allocate separately for Bioanalyzer sizing and sequencing',
                StepKind.SPLIT, ((clean_library, InputRole.TEMPLATE),), (qc, production),
                changes_molecule=False, source=SOURCE)
    analyzer = graph.input('bioanalyzer', 'Agilent 2100 Bioanalyzer', MaterialKind.CONDITION)
    measured = graph.product('sizing_result', 'Analytical library size and purity profile', MaterialKind.QC)
    assayed = graph.product('sizing_assayed', 'Assayed indexed DNA aliquot',
                            MaterialKind.QC, state=qc.state)
    graph.react('measure_size', 'Verify fragment size distribution and purity', StepKind.GENERIC,
                ((qc, InputRole.TEMPLATE), (analyzer, InputRole.CONDITION)), (measured, assayed),
                changes_molecule=False, source=SOURCE)
    graph.mark_terminal(Terminal(measured.id, Disposition.QC, 'Separate analytical result.'))
    graph.mark_terminal(Terminal(assayed.id, Disposition.QC, 'Physical analytical material.'))
    run_source = 'Published Methods, Sequencing, text lines 2582–2588'
    instrument = graph.input('miseq', 'Illumina MiSeq', MaterialKind.CONDITION, source=run_source)
    submitted = graph.product('submitted_library', 'Total cytoplasmic library at MiSeq acquisition',
                              MaterialKind.LIBRARY, state=production.state)
    graph.react('submit_library', 'Submit the retained cytoplasmic library to the MiSeq',
                StepKind.GENERIC, ((production, InputRole.TEMPLATE),
                                   (instrument, InputRole.CONDITION)), (submitted,),
                changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope((instrument.id, 'submit_library', submitted.id), run_source)
    graph.sequence(submitted, SequencingPlan(
        library=indexed_library(),
        primers=(sp.NEXTERA["R1"], sp.NEXTERA["I1"], sp.NEXTERA["I2"], sp.NEXTERA["R2"]),
        acquired_roles=("Read 1", "Read 2"),
        unassigned_roles=("Index 1 (i7)", "Index 2 (i5)"),
        read_lengths={"Read 1": 300, "Read 2": 300},
        read_uses={"Read 1": "include", "Read 2": "include"},
        limitation="The Methods report paired 300-base MiSeq acquisition and combine multiple "
                   "runs. The libraries are multiplex indexed with Nextera XT index primers, "
                   "but the index members and index-read settings are not reported. The paired "
                   "MiSeq deposit SRR12016856 for GSM4616432 is a randomly primed HEK293 "
                   "cytoplasmic RNA library with variable stored mate lengths (mean 244.07 "
                   "and 245.39 bases)."))
    graph.declare_reviewed_scope(
        ("buffer_exchanged_cdna", "tagment_input_amount", "cdna_dilution_water", "dilute_cdna", "second_strand_mix", "second_strand_buffer", "second_strand", second_strand_hold.id, "spri", elution.id, "recover_duplex",
         "allocate_duplex", "tagment_mix", "tagment_mix_roles", "tagment_buffer", "tagment",
         "tagment_cooling", "cool_tagmentation", "cooled_tagged_dna", "nt_buffer", nt_hold.id,
         "neutralize", "pcr_master", "forward_index", "reverse_index", "initial_extension", "pcr",
         "final_beads", "library_cleanup", "library", "allocate_sizing", "bioanalyzer",
         "measure_size", "sequencing_library"),
        SOURCE,
    )
    graph.add_source_item(SourceItem("nebnext", "Second-strand reagent mechanism and exact precursor geometry",
                                     "NEBNext Second Strand Synthesis Enzyme Mix and Reaction Buffer, study-era version. "
                                     "The E6111 and E6110 manufacturer instructions both use the reported reagent names "
                                     "and aliquots. These matches do not identify the study stock."))
    graph.add_source_item(SourceItem("nextera_xt", "Tagmentation, neutralization, and indexing geometry",
                                     "Published Methods lines 2569–2579 identify Amplicon Tagment Mix and "
                                     "forward/reverse Nextera XT indexing primers. The February 2018 "
                                     "Illumina guide 15031942 v03 confirms the kit's reagent names "
                                     "and lists multiple index kit sets. The actual study set, occupied "
                                     "contacts and acquisition settings remain open. Table 3 primer orders "
                                     "belong to the separate targeted preparation."))
    graph.cover_source_item(SourceCoverage("nebnext", "modelled", target="second_strand", reason=NEBNEXT_REVIEW))
    graph.cover_source_item(SourceCoverage("nextera_xt", "modelled", target="pcr", reason=NEXTERA_REVIEW))
    return graph


NEBNEXT_REVIEW = (
    "Reviewed 2026-12-20: Weidmann et al. published Methods (lines 2559–2568) name NEBNext "
    "Second Strand Synthesis Enzyme Mix and Reaction Buffer with their volumes, 16 °C for 2.5 h "
    "and 0.8× SPRI. NEB E6111/E6110 instructions (read) describe the standard non-directional "
    "second-strand reaction. This is standard vendor chemistry (2026-12-20 rule): the product is "
    "a double-stranded cDNA whose insert bases are unknown, drawn as a paired placeholder; no "
    "study-specific modification is reported.")
NEXTERA_REVIEW = (
    "Reviewed 2026-12-20: published Methods lines 2569–2579 name the Nextera XT DNA Library Prep "
    "Kit (Amplicon Tagment Mix, Tagment DNA Buffer, NT Buffer, Nextera PCR Master Mix, forward and "
    "reverse indexing primers). Nextera XT is standard vendor chemistry: the S5/S7 transferred "
    "adapters, mosaic end, N5xx/N7xx index primer layout and Nextera sequencing primers are drawn "
    "from lib/nextera.py and marked inferred under the 2026-12-20 rule, checked against Illumina "
    "guide 15031942 Rev. C and the Illumina adapter-sequence table. The study does not report its "
    "index members; they are shown as 8-base placeholders.")


def render_page():
    from protocol_views import SequencingReadout, assemble_page

    graph = protocol_graph().require_publishable()
    route = workflow_from_protocol_graph(
        graph, "submitted_library", stop_steps={"allocate_duplex"},
        omit_unchanged={"cool_tagmentation", "neutralize", "library_cleanup",
                        "allocate_sizing", "submit_library"})
    return assemble_page(graph, [
        head("RNP-MaP"), '<main class="wrap" data-protocol-complete="true"><h1>RNP-MaP</h1>',
        '<p>RNP-MaP crosslinks proteins bound to RNA in cells and records the crosslink sites as '
        'mutations during MaP reverse transcription. This page follows the randomly primed cDNA '
        'from total cytoplasmic RNA through second-strand synthesis, Nextera XT tagmentation and '
        'index PCR. <a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        '<p><a href="https://doi.org/10.1038/s41587-020-0709-7">Weidmann et al., Nature '
        'Biotechnology (2021)</a> · <a href="01_identity.html">Research notes and source evidence</a></p>',
        info('INFERRED — the study names the Nextera XT kit but not its index members. The '
             'transferred adapters, index primers and sequencing primers are standard Nextera XT '
             'sequences, drawn as inferred with 8-base placeholder indexes. The cDNA insert bases '
             'are unknown.'),
        AnnotationSlot.INTRO,
        '<h2>From double-stranded cDNA to the indexed library</h2>',
        workflow_panel(route),
        '<details><summary>Second-strand synthesis and full library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "submitted_library")),
        '</details>',
        SequencingReadout(
            "submitted_library",
            caption="INFERRED — indexed Nextera XT cytoplasmic library with Nextera primers",
            note=("Both reads cover the cDNA insert. ShapeMapper 2 aligns them to the RNA and "
                  "counts the mutations that MaP reverse transcription left at crosslinked or "
                  "modified nucleotides. The index reads separate multiplexed libraries; their "
                  "settings are not reported. Example deposit: SRR12016856.")),
        "</main>",
    ])


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("Second-strand synthesis consumes diluted buffer-exchanged MaP cDNA",
          (graph.steps["dilute_cdna"].inputs[0].material, graph.steps["second_strand"].inputs[0].material),
          ("buffer_exchanged_cdna", "diluted_cdna"))
    check("The SPRI handoff consumes the second-strand reaction products",
          graph.steps["recover_duplex"].inputs[0].material, "duplex_cdna")
    check("Recovered library proceeds to acquisition",
          graph.terminals["submitted_library"].disposition, Disposition.SEQUENCING)
    check("Tagmentation uses the selected 1 ng dsDNA aliquot",
          graph.steps["tagment"].inputs[0].material, "selected_duplex")
    check("Publication gate accounts for every source item", graph.publication_problems(), [])
    check("Finished page carries the completion marker",
          'data-protocol-complete="true"' in render_page(), True)
    check.report()
