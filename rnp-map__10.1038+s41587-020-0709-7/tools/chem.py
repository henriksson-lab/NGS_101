"""Private RNP-MaP preview of the mammalian cDNA-to-library handoff."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from chemdraw import (MolecularState, Scene, Segment, Workflow, panel,
                      workflow_from_protocol_graph, workflow_panel)
from nextera import ME
from page import head, info
from pcr import PCRGeometry
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceItem, StepKind, Terminal)
from protocol_model import molecule, role

PAGE_FILE = "rnp-map.html"
SOURCE = ("Weidmann et al., doi:10.1038/s41587-020-0709-7, Methods, "
          "Second-strand synthesis, fragmentation and amplification of long RNA MaP libraries")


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
    selected = graph.product("selected_duplex", "5 µL of 0.2 ng/µL cytoplasmic dsDNA for tagmentation",
                             MaterialKind.MOLECULAR, state=recovered.state)
    rest = graph.product("duplex_remainder", "Recovered DNA outside the selected aliquot",
                         MaterialKind.MOLECULAR, state=recovered.state)
    graph.react("allocate_duplex", "Select the reported dsDNA aliquot",
                StepKind.SPLIT, ((recovered, InputRole.TEMPLATE),), (selected, rest))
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
    mosaic_end = Segment("Nextera XT shared mosaic end", ME, "me", inferred=True)
    tagged_state = Scene()
    tagged_state.strand("transferred", (
        role("ATM-derived 5′ handle, member unassigned"), mosaic_end, role("cDNA"),
    ), label="INFERRED — regional view of one transferred ATM end")
    tagged_state.note("transferred", "Other cDNA ends and reaction companions are outside this regional view.")
    tagged = graph.product("tagged_dna", "Tagged cDNA fragments and reaction companions",
                           MaterialKind.MOLECULAR, state=tagged_state, inferred=True)
    graph.react("tagment", "INFERRED — regional Nextera XT end of the tagged cytoplasmic cDNA", StepKind.TAGMENTATION,
                ((selected, InputRole.TEMPLATE), (atm, InputRole.CATALYST),
                 (loaded, InputRole.STRUCTURAL), (tagment_buffer, InputRole.CONDITION),
                 (tagment_temperature, InputRole.CONDITION)), (tagged,))
    cooling = graph.input("tagment_cooling", "Cool the whole tagmentation reaction to 10 °C",
                          MaterialKind.CONDITION, source=SOURCE)
    cooled = graph.product("cooled_tagged_dna", "Cooled tagmentation mixture",
                           MaterialKind.MOLECULAR, state=tagged.state)
    graph.react("cool_tagmentation", "Cool to the reported neutralization temperature",
                StepKind.THERMAL_TREATMENT,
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
    master = graph.input("pcr_master", "Nextera PCR Master Mix", MaterialKind.CATALYST)
    fwd = graph.input("forward_index", "Selected forward indexing primer", MaterialKind.OLIGO)
    rev = graph.input("reverse_index", "Selected reverse indexing primer", MaterialKind.OLIGO)
    index_reagents = ((master, InputRole.CATALYST), (fwd, InputRole.STRUCTURAL),
                      (rev, InputRole.STRUCTURAL))
    _, retained_mosaic_end, intervening_cdna = neutralized.state.strands["transferred"].segs
    end_copy = Scene.duplex(
        [retained_mosaic_end, intervening_cdna],
        unpaired=(intervening_cdna.name + "'",),
        label="INFERRED — common mosaic end after local copying",
    )
    end_copy.note("top", "The transferred sequence is now shown with a complementary copy. "
                  "The adjacent cDNA, other end and exact extent of extension remain open.")
    extended = graph.product("initial_extension_dna", "The same mixture after the initial extension",
                             MaterialKind.MOLECULAR, state=end_copy, inferred=True)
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
    graph.react("initial_extension", "INFERRED — copy the transferred mosaic interval during the initial extension",
                StepKind.EXTENSION, ((neutralized, InputRole.TEMPLATE), *index_reagents, (initial_hold, InputRole.CONDITION)),
                (extended, *(reagent for reagent, _ in carried_reagents)), source=SOURCE)
    amplified = graph.product("indexed_dna", "Indexed DNA and PCR companions",
                              MaterialKind.MOLECULAR, state=extended.state, inferred=True)
    graph.react("pcr", "INFERRED — regional duplex from PCR in the same reaction mixture",
                StepKind.PCR, ((extended, InputRole.TEMPLATE), *carried_reagents, (indexing_program, InputRole.CONDITION)),
                (amplified,), geometry=PCRGeometry.unavailable(
                    extended.state,
                    reason="The Methods identify the primer classes and cycle schedule. "
                           "Actual index members and occupied sites remain open."))
    final_beads = graph.input("final_beads", "SPRI cleanup", MaterialKind.CONDITION)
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
        acquired_roles=("Read 1", "Read 2"), read_lengths={"Read 1": 300, "Read 2": 300},
        read_uses={role: "Align the MaP cDNA sequence and count mutations."
                   for role in ("Read 1", "Read 2")},
        limitation="The Methods report paired 300-base MiSeq acquisition and combine multiple "
                   "runs. The paired MiSeq deposit SRR12016856 for GSM4616432 is a "
                   "randomly primed HEK293 cytoplasmic RNA library. The archive reports "
                   "variable stored lengths, mean 244.07 and 245.39 bases. Exact sequencing-primer landing "
                   "and acquired index roles remain open."))
    graph.declare_reviewed_scope(
        ("buffer_exchanged_cdna", "cdna_dilution_water", "dilute_cdna", "second_strand_mix", "second_strand_buffer", "second_strand", second_strand_hold.id, "spri", elution.id, "recover_duplex",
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
    return graph


def render_page():
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing["submitted_library"]
    start = graph.materials['diluted_cdna']
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, action, note in (
        ('recovered_duplex', 'Make and recover double-stranded cDNA',
         'The selected duplex retains the mutations encoded during reverse transcription.'),
        ('tagged_dna', 'Tag a cDNA fragment with a transposase-derived end',
         'The named Nextera XT chemistry supports the inferred shared mosaic interval.'),
        ('initial_extension_dna', 'Copy the transferred end before indexed PCR',
         'The representative local complement illustrates fill-in. Complete ends remain open.'),
        ('submitted_library', 'Amplify and recover the sequencing library',
         'The local copied end persists through PCR and recovery. The actual index members remain open.'),
    ):
        output = graph.materials[key]
        retained.react(action, output.state.rows(), name=output.label, note=note)
    return "\n".join([
        head("RNP-MaP"), '<main class="wrap"><h1>RNP-MaP</h1>',
        '<p><a href="01_identity.html">Research notes</a></p>',
        info('This worked route follows randomly primed cDNA from human total cytoplasmic '
             'RNA into the retained Nextera XT sequencing library.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table(
            (read_spec(role, plan.read_lengths[role], plan.read_uses[role], "include")
             for role in plan.acquired_roles), plan.limitation,
        ),
        '<p>The mapped base changes report modifications through reverse transcription. '
        'The matched sequencing example is '
        '<a href="https://www.ncbi.nlm.nih.gov/sra/SRR12016856">SRR12016856</a>.</p>',
        panel(graph.materials["submitted_library"].state.rows(),
              caption="INFERRED — local retained mosaic end on the submitted cDNA"),
        '<h2>From the MaP cDNA to the sequencing library</h2>',
        workflow_panel(retained),
        '<details><summary>Full cDNA preparation and library recovery</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "submitted_library")),
        '</details>',
        '<details><summary>Mosaic-end evidence</summary>',
        info('The shared Nextera XT mosaic end is inferred from the named stock and the '
             'Illumina adapter sequence table. '
             '<a href="https://support-docs.illumina.com/SHARE/AdapterSequences/Content/Nextera_Illumina-Sequences.htm">'
             'Illumina Nextera XT adapter sequences</a>'),
        '</details>',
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
    check("Private preview has no publication marker", "data-protocol-complete=" in render_page(), False)
    check("The indexed product retains the copied mosaic end",
          graph.materials['indexed_dna'].state is graph.materials['initial_extension_dna'].state, True)
    check.report()
