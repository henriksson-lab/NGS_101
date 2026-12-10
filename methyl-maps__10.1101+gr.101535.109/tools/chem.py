"""Private Methyl-MAPS preview of human DNA mate-pair recovery before PCR."""
from copy import deepcopy
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, panel,
                      workflow_from_protocol_graph, workflow_panel)
from assembly_geometry import dna_window
from adapter_ligation import AdapterLigationGeometry
from endprep import blunt_duplex_scene
from page import head, info, table
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (DepositedReadLayout, Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, SourceItem, StepKind, Terminal)
from protocol_views import deposited_read_layouts

PAGE_FILE = "methyl-maps.html"
SOURCE = "Edwards et al., doi:10.1101/gr.101535.109, Methods: Paired-end library preparation"

SOLID_GUIDE = ('Applied Biosystems SOLiD 3 Plus System Library Preparation Guide PN 4442697A, '
               'October 2009, §3.2 Fig. 9 and Appendix D pp. 216, 218; historical comparator')
SOLID_2_PROTOCOL = ('Applied Biosystems SOLiD System 2 Mate-Paired Library Preparation, '
                    'PN 4415134 Rev. A, December 2008, pp. 4–6; comparator for bead-bound nick translation. '
                    'Its dilution and control PCR differ from the study’s cycle-selection assay.')
SOLID_MATE_PAIR_NOTE = ('Applied Biosystems, SOLiD System Mate-Paired Libraries application '
                        'note 139AP06-01 (January 2008), Figures 1 and 2')
ECOP15I_SITE_SOURCE = "https://www.neb.com/en/products/r0646-ecop15i"
ECOP15I_MOTIF = "CAGCAG"
P1_PRIMER = 'CCACTACGCCTCCGCTTTCCTCTCTATG'
P2_PRIMER = 'CTGCCCCGGGTTCCTCATTCT'
P1_ADAPTOR = 'CCACTACGCCTCCGCTTTCCTCTCTATGGGCAGTCGGTGAT'
P2_ADAPTOR = 'AGAGAATGAGGAACCCGGGGCAGTT'


def solid_reference_contacts(interior=None):
    if interior is None:
        interior = (Segment('Mate tags and internal adaptor', 'X' * 24, placeholder=True,
                            inferred=True, note='Regional view with symbolic width.'),)
    template = Construct([
        Segment('P1 adapter region', P1_ADAPTOR, inferred=True),
        *interior,
        Segment('P2 adapter region', P2_ADAPTOR, inferred=True),
    ])
    return PCRGeometry.exact(
        template, PCRPrimer('Guide Library PCR Primer 1', P1_PRIMER),
        PCRPrimer('Guide Library PCR Primer 2', P2_PRIMER),
        statement='Figure 9 establishes opposing P1/P2 contacts in the guide. Study stock revision '
                  'and recessed-end structure on the native on-bead template remain unassigned. '
                  'The 2 × 25 workflow in SOLiD 4 guide 4445673B pp. 44–46 assigns these '
                  'primer roles to library amplification; native sequencing contacts remain open.')


def protocol_graph():
    graph = ProtocolGraph("Methyl-MAPS mate-pair capture", authority=SOURCE,
                          representation="published_instance")
    tag_one = Segment("First genomic tag", "X" * 8, placeholder=True)
    internal = Segment("T30B biotinylated internal adaptor region", "X" * 8, placeholder=True)
    tag_two = Segment("Opposing genomic tag", "X" * 8, placeholder=True)
    raw_duplex = Scene.duplex(
        [tag_one, internal, tag_two], label="Duplex interior of the EcoP15I-released mate pair",
    )
    raw_duplex.note("top", "T30B links the two genomic ends. The drawing leaves the pre-repair "
                         "cut registers, overhangs and exact oligo sequence open.")
    cap_window = Scene.duplex(
        [Segment("CAP outside depicted region", "X" * 8, placeholder=True),
         Segment("EcoP15I recognition interval", ECOP15I_MOTIF),
         Segment("Linked DNA beyond the recognition interval", "X" * 8, placeholder=True)],
        on="EcoP15I recognition interval",
        label="Local CAP interval in the circular mate-pair precursor",
    )
    cap_window.note("top", "Only the EcoP15I motif is assigned. Full CAP oligos and cut registers remain open.")
    circles = graph.input("cap_circles", "CAP-bearing circular human RE-compartment genomic DNA",
                          MaterialKind.MOLECULAR, state=cap_window, primary=True, source=SOURCE)
    enzyme = graph.input("release_ecop15i", "EcoP15I recognizing the CAP adaptor motif",
                         MaterialKind.CATALYST, source=ECOP15I_SITE_SOURCE)
    raw_tags = graph.product(
        "released_tags", "Human RE-compartment mate pair released by EcoP15I",
        MaterialKind.MOLECULAR, state=raw_duplex, source=SOURCE,
    )
    rest = graph.product("released_other_dna", "Other fragments in the same EcoP15I digest",
                         MaterialKind.MOLECULAR)
    graph.react("release_mate_pair", "Release the linked mate tags by cutting from the CAP sites",
                StepKind.DIGESTION, ((circles, InputRole.TEMPLATE), (enzyme, InputRole.CATALYST)),
                (raw_tags, rest), source=SOURCE + "; EcoP15I recognition motif from " + ECOP15I_SITE_SOURCE)
    graph.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED,
                                 "Other cleavage products remain in the digest. Their exact fate is open."))
    graph.declare_reviewed_scope(("cap_circles", enzyme.id, "release_mate_pair"),
                                 SOURCE + "; " + ECOP15I_SITE_SOURCE)
    klenow = graph.input("tag_repair_klenow", "Klenow fragment for tag-end repair",
                         MaterialKind.CATALYST, source=SOURCE)
    repair_nucleotides = graph.input("tag_repair_dntps", "Deoxynucleotides for tag-end repair",
                                    MaterialKind.MOLECULAR, source=SOURCE)
    precursor = graph.product(
        "repaired_tags", "Human RE-compartment mate pairs after Klenow repair",
        MaterialKind.MOLECULAR,
        state=blunt_duplex_scene(
            Construct([tag_one, internal, tag_two]),
            label="Local repaired duplex with retained internal biotin adaptor"),
    )
    graph.react("repair_released_tags", "Repair the released mate-pair ends with Klenow",
                StepKind.END_REPAIR,
                ((raw_tags, InputRole.TEMPLATE), (klenow, InputRole.CATALYST),
                 (repair_nucleotides, InputRole.NUCLEOTIDES)),
                (precursor,), source=SOURCE)
    graph.declare_reviewed_scope((raw_tags.id, klenow.id, repair_nucleotides.id,
                                  "repair_released_tags"), SOURCE + "; " + SOLID_MATE_PAIR_NOTE)
    linkers = graph.input(
        "mate_pair_linkers", "Study P1ds and P2ds linkers", MaterialKind.ADAPTER)
    ligase = graph.input("tag_ligase", "20 U of Ambion T4 DNA ligase", MaterialKind.CATALYST)
    ligation_atp = graph.input("tag_ligation_atp", "250 µM ATP in the source ligation",
                               MaterialKind.CONDITION, source=SOURCE)
    linked_tags = Scene.duplex(
        list(precursor.state.strands["top"].segs),
        label="Selected internal duplex interval of the P1ds/P2ds-linked mate pair",
    )
    linked_tags.note("top", "The linkage to the external P1ds and P2ds bodies lies outside this view.")
    preparation = graph.product(
        "linked_tags", "Human RE-compartment mate-pair preparation after P1/P2 linker ligation",
        MaterialKind.MOLECULAR, state=linked_tags,
    )
    graph.react(
        "attach_mate_pair_linkers", "Ligate P1ds and P2ds linkers before streptavidin capture",
        StepKind.LIGATION,
        ((precursor, InputRole.TEMPLATE), (linkers, InputRole.STRUCTURAL),
         (ligase, InputRole.CATALYST), (ligation_atp, InputRole.CONDITION)),
        (preparation,), source=SOURCE,
        geometry=AdapterLigationGeometry.unavailable(
            "The original Methods identify the Klenow-repaired precursor and P1ds/P2ds linkers. "
            "The study linker ends and sealed junctions remain unresolved.", precursor.state))
    beads = graph.input("m280", "Streptavidin M280 beads", MaterialKind.SELECTION)
    retained = graph.product("retained", "Bead-bound mate-pair DNA", MaterialKind.MOLECULAR,
                             state=preparation.state)
    other = graph.product("unbound", "Unbound capture fraction", MaterialKind.MOLECULAR)
    graph.react("capture", "Capture DNA through biotin on the internal adaptor", StepKind.AFFINITY_CAPTURE,
                ((preparation, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (retained, other))
    graph.mark_terminal(Terminal(other.id, Disposition.UNRESOLVED,
                                 "Outside the retained bead route; molecular recovery is unquantified."))

    washed = retained
    bbw = graph.input("bbw_wash", "BBW buffer", MaterialKind.CONDITION)
    bw = graph.input("bw_wash", "BW buffer", MaterialKind.CONDITION)
    neb = graph.input("neb_wash", "NEB Buffer 2", MaterialKind.CONDITION)
    for index, buffer in enumerate((bbw, bw, bw, neb), 1):
        kept_id = "washed_beads" if index == 4 else f"washed_beads_{index}"
        kept = graph.product(kept_id, f"Bead-bound mate-pair DNA after wash {index}",
                             MaterialKind.MOLECULAR, state=washed.state)
        separated = graph.product(f"wash_remainder_{index}", f"Removed liquid from wash {index}",
                                  MaterialKind.WASTE)
        graph.react(f"wash_{index}", f"Wash the captured DNA with {buffer.label}",
                    StepKind.CLEANUP, ((washed, InputRole.TEMPLATE),
                                       (buffer, InputRole.CONDITION)), (kept, separated),
                    changes_molecule=False)
        graph.discard(separated, "Removed from the retained bead preparation.")
        washed = kept

    polymerase = graph.input("pol_i", "DNA polymerase I", MaterialKind.CATALYST)
    dntps = graph.input("dntps", "Deoxynucleotides", MaterialKind.MOLECULAR)
    nick_translation = graph.input("nick_translation_condition",
                                   "NEB Buffer 2 and the study’s on-bead incubation",
                                   MaterialKind.CONDITION)
    bound_template = graph.product(
        "bead_pcr_input", "Polymerase-treated on-bead template for the L-PCR primers", MaterialKind.MOLECULAR,
        state=deepcopy(washed.state),
    )
    bound_template.state.note(
        "top", "Nick translation acts on the retained linker-bearing molecule. "
        "Its internal adaptor and genomic tag intervals remain in the depicted class. "
        "The terminal extent of gap filling remains unresolved.",
    )
    graph.react("pol_i_treatment", "Nick-translate bead-bound mate-pair DNA with DNA polymerase I", StepKind.EXTENSION,
                ((washed, InputRole.TEMPLATE), (polymerase, InputRole.CATALYST),
                 (dntps, InputRole.STRUCTURAL), (nick_translation, InputRole.CONDITION)),
                (bound_template,), source=SOURCE + "; nick-translation role corroborated by " + SOLID_2_PROTOCOL)
    test_input = graph.product("test_template", "Bead-associated template for the test PCR",
                               MaterialKind.MOLECULAR, state=bound_template.state)
    production_input = graph.product("production_template", "Bead-associated template for production PCR",
                                     MaterialKind.MOLECULAR, state=bound_template.state)
    graph.react("allocate_pcr", "Allocate the test and production PCR templates",
                StepKind.SPLIT, ((bound_template, InputRole.TEMPLATE),),
                (test_input, production_input))
    interior = production_input.state.strands['top'].segs
    reference = solid_reference_contacts(interior)
    amplified = Scene.duplex(dna_window(reference.template, reference.forward_hit.start,
                                         reference.reverse_hit.end, prefix='',
                                         whole_placeholders=True),
                             label='INFERRED — guide-bounded product retaining the bead-template interior')
    amplified.note('top', 'The copied internal adaptor sequence remains unassigned. '
                          'The physical biotin mark stays on the precursor.')
    test_product = graph.product("test_pcr_product", "Test mate-pair PCR product",
                                 MaterialKind.QC, state=amplified, inferred=True, source=SOLID_GUIDE)
    production_product = graph.product("production_pcr_product", "Production mate-pair PCR product",
                                       MaterialKind.MOLECULAR, state=amplified, inferred=True, source=SOLID_GUIDE)
    production_cycles = graph.product("production_cycles", "Production cycle choice informed by test PCR",
                                      MaterialKind.CONDITION)
    for label, substrate, product in (("test", test_input, test_product),
                                      ("production", production_input, production_product)):
        p1 = graph.input(label + "_p1", "L-PCR-P1; guide comparator shown", MaterialKind.OLIGO,
                         state=Construct([Segment('Guide primer P1', P1_PRIMER, inferred=True)]),
                         inferred=True, source=SOLID_GUIDE)
        p2 = graph.input(label + "_p2", "L-PCR-P2; guide comparator shown", MaterialKind.OLIGO,
                         state=Construct([Segment('Guide primer P2', P2_PRIMER, inferred=True)]),
                         inferred=True, source=SOLID_GUIDE)
        mix = graph.input(label + "_mix", "Platinum PCR SuperMix", MaterialKind.MOLECULAR)
        enzyme = graph.product(label + "_enzyme", "Catalytic contribution of Platinum PCR SuperMix",
                               MaterialKind.CATALYST)
        reagents = graph.product(label + "_pcr_components", "Other contributions of the same PCR SuperMix",
                                 MaterialKind.CONDITION)
        graph.react(label + "_mix_components", "Identify functions within the supplied PCR SuperMix",
                    StepKind.GENERIC, ((mix, InputRole.TEMPLATE),), (enzyme, reagents),
                    changes_molecule=False, source=SOURCE)
        graph.react(label + "_pcr",
                    "INFERRED product — test PCR for the expected 156-base band" if label == "test"
                    else "INFERRED product — amplify on-bead mate-pair DNA for 18–22 cycles",
                    StepKind.PCR,
                    ((substrate, InputRole.TEMPLATE), (p1, InputRole.STRUCTURAL),
                     (p2, InputRole.STRUCTURAL), (enzyme, InputRole.CATALYST),
                     (reagents, InputRole.CONDITION)) + (
                         ((production_cycles, InputRole.CONDITION),) if label == "production" else ()
                     ), (product,), geometry=PCRGeometry.unavailable(
                        substrate.state,
                        reason="The guide reference supports both primer contacts. Study "
                               "primer orders and native occupancy on beads remain unresolved."))
        if label == "test":
            measured = graph.product("test_assessed", "Assessed PCR band and titration", MaterialKind.QC)
            graph.react("choose_production_cycles", "Check the expected band and select production cycles",
                        StepKind.GENERIC, ((test_product, InputRole.TEMPLATE),),
                        (measured, production_cycles), changes_molecule=False, source=SOURCE)
    graph.mark_terminal(Terminal(measured.id, Disposition.QC,
                                 "Analytical product stays out of the production library."))
    graph.declare_reviewed_scope(("choose_production_cycles",), SOURCE)
    band_source = 'Edwards et al., Methods, Paired-end library preparation.'
    pooled = graph.product("pooled_production_pcr", "Combined production PCR reactions",
                           MaterialKind.MOLECULAR, state=amplified, inferred=True)
    graph.react("pool_production_pcr", "Combine the parallel production PCR reactions",
                StepKind.GENERIC, ((production_product, InputRole.TEMPLATE),), (pooled,),
                changes_molecule=False, source=band_source)
    pre_page_ethanol = graph.input("pre_page_ethanol", "Ethanol precipitation before PAGE",
                                   MaterialKind.SELECTION, source=band_source)
    recovered_pool = graph.product("recovered_pcr_pool", "Recovered DNA from the production pool",
                                   MaterialKind.MOLECULAR, state=amplified, inferred=True)
    pool_waste = graph.product("pre_page_supernatant", "Removed precipitation supernatant",
                               MaterialKind.WASTE)
    graph.react("recover_pcr_pool", "Precipitate the combined PCR products before PAGE",
                StepKind.CLEANUP, ((pooled, InputRole.TEMPLATE), (pre_page_ethanol, InputRole.SELECTION)),
                (recovered_pool, pool_waste), source=band_source)
    graph.discard(pool_waste, "Removed during recovery of the pooled PCR DNA.")
    page = graph.input("page_selection", "Preparative 6% DNA retardation PAGE",
                       MaterialKind.SELECTION, source=band_source)
    band_view = deepcopy(recovered_pool.state)
    band_view.note("top", "The 156-base band retains the guide-bounded reference PCR product. "
                         "The actual study adapter orders and occupied contacts remain open.")
    interior_with_ends = band_view.strands["top"].segs
    gel_slice = graph.product("selected_gel_slice", "Shredded gel slice containing the 156-base band",
                              MaterialKind.MOLECULAR, state=band_view)
    waste = graph.product("gel_remainder", "DNA and gel outside the recovered fraction",
                          MaterialKind.WASTE)
    graph.react("select_band", "Excise the 156-base production-library band", StepKind.SELECTION,
                ((recovered_pool, InputRole.TEMPLATE), (page, InputRole.SELECTION)),
                (gel_slice, waste), source=band_source)
    graph.discard(waste, "Outside the source-selected gel fraction.")
    gel_workup = graph.input("page_elution_supply", "Ammonium acetate in TE and a 0.45 µm spin filter",
                            MaterialKind.SELECTION, source=band_source)
    eluate = graph.product("page_eluate", "DNA-containing liquid separated from the shredded gel",
                           MaterialKind.MOLECULAR, state=band_view)
    gel_residue = graph.product("page_residue", "Separated gel and spin-filter residue", MaterialKind.WASTE)
    graph.react("elute_band", "Elute DNA and separate the liquid from the shredded gel", StepKind.CLEANUP,
                ((gel_slice, InputRole.TEMPLATE), (gel_workup, InputRole.SELECTION)),
                (eluate, gel_residue), source=band_source)
    graph.discard(gel_residue, "Excluded after the gel and DNA eluate were separated.")
    ethanol = graph.input("post_page_ethanol", "Ethanol precipitation and DNA resuspension",
                          MaterialKind.SELECTION, source=band_source)
    redissolved = graph.product("post_page_redissolved", "Resuspended precipitate from the DNA eluate",
                                MaterialKind.MOLECULAR, state=band_view)
    precip_waste = graph.product("post_page_supernatant", "Ethanol precipitation supernatant",
                                 MaterialKind.WASTE)
    graph.react("precipitate_band", "Precipitate DNA from the recovered liquid and resuspend",
                StepKind.CLEANUP, ((eluate, InputRole.TEMPLATE), (ethanol, InputRole.SELECTION)),
                (redissolved, precip_waste), source=band_source)
    graph.discard(precip_waste, "Excluded when the precipitated DNA was recovered.")
    minelute = graph.input("minelute_stock", "Qiagen MinElute Reaction Cleanup Kit",
                           MaterialKind.SELECTION, source=band_source)
    selected = graph.product("selected_band", "Purified 156-base library in 40 µL of 10 mM Tris",
                             MaterialKind.MOLECULAR, state=band_view)
    column_waste = graph.product("minelute_waste", "Excluded MinElute workup fractions", MaterialKind.WASTE)
    graph.react("cleanup_selected_band", "Purify the resuspended band DNA with MinElute",
                StepKind.CLEANUP, ((redissolved, InputRole.TEMPLATE), (minelute, InputRole.SELECTION)),
                (selected, column_waste), source=band_source)
    graph.discard(column_waste, "Excluded by the named column cleanup.")
    graph.declare_reviewed_scope(("pool_production_pcr", "pre_page_ethanol", "recover_pcr_pool",
                                  "page_elution_supply", "elute_band", "post_page_ethanol",
                                  "precipitate_band", "minelute_stock", "cleanup_selected_band"),
                                 band_source)
    qubit_sample = graph.product("qubit_sample", "Library aliquot for Qubit quantification",
                                 MaterialKind.MOLECULAR, state=selected.state)
    chip_sample = graph.product("chip_sample", "Library aliquot for Bioanalyzer sizing and quantification",
                                MaterialKind.MOLECULAR, state=selected.state)
    retained = graph.product("library_after_qc", "Library stock retained after analytical sampling",
                             MaterialKind.MOLECULAR, state=selected.state)
    graph.react("allocate_library_qc", "Allocate separate Qubit and Bioanalyzer samples",
                StepKind.SPLIT, ((selected, InputRole.TEMPLATE),),
                (retained, qubit_sample, chip_sample), changes_molecule=False, source=band_source)
    for key, sample, method in (
        ("qubit", qubit_sample, "Qubit fluorometer"),
        ("bioanalyzer", chip_sample, "Bioanalyzer DNA 1000 LabChip"),
    ):
        assay = graph.input(key + "_assay", method, MaterialKind.CONDITION, source=band_source)
        used = graph.product(key + "_assayed", "Assayed analytical material", MaterialKind.QC)
        graph.react(key + "_measure", "Analyze the aliquot on the " + method,
                    StepKind.GENERIC, ((sample, InputRole.ANALYTE), (assay, InputRole.CONDITION)),
                    (used,), changes_molecule=False, source=band_source)
        graph.mark_terminal(Terminal(used.id, Disposition.QC, "Outside the production library."))
    graph.declare_reviewed_scope((
        "allocate_library_qc", "qubit_assay", "qubit_measure",
        "bioanalyzer_assay", "bioanalyzer_measure",
    ), band_source)
    bead_guide = 'Applied Biosystems SOLiD 3 Plus Templated Bead Preparation Guide 4442695A, pp. 1–3, 8–11'
    epcr = graph.input("solid_emulsion", "SOLiD emulsion PCR conditions, exact study scale unassigned",
                       MaterialKind.CONDITION)
    beads = graph.input("solid_p1_beads", "Guide-reference P1 DNA beads", MaterialKind.SELECTION)
    primer_one = graph.input("solid_emulsion_primer_one", "Guide-reference ePCR primer 1",
                             MaterialKind.OLIGO, inferred=True, source=bead_guide)
    primer_two = graph.input("solid_emulsion_primer_two", "Guide-reference ePCR primer 2",
                             MaterialKind.OLIGO, inferred=True, source=bead_guide)
    polymerase = graph.input("solid_emulsion_polymerase", "Guide-reference AmpliTaq Gold DNA Polymerase",
                             MaterialKind.CATALYST, inferred=True, source=bead_guide)
    bead_template = Scene()
    bead_template.strand("Bead-bound source reference", interior_with_ends,
                         label="INFERRED — bead-bound copy with both mate tags and internal adaptor")
    bead_template.note("Bead-bound source reference", "The view retains the copied interval. "
                       "The exact occupied P1 and P2 ends remain open.")
    emulsion = graph.product("solid_emulsion_product", "Emulsion with templated and untemplated beads",
                             MaterialKind.MOLECULAR, state=bead_template, inferred=True)
    graph.react("emulsion_pcr", "Prepare bead-bound templates by SOLiD emulsion PCR",
                StepKind.PCR, ((retained, InputRole.TEMPLATE), (epcr, InputRole.CONDITION),
                               (beads, InputRole.SELECTION), (primer_one, InputRole.STRUCTURAL),
                               (primer_two, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (emulsion,), geometry=PCRGeometry.unavailable(
                    retained.state, reason="The guide lists two ePCR primers and P1 DNA beads. "
                    "The study's historical stock, native contacts and product occupancy remain open."),
                source=bead_guide)
    graph.declare_reviewed_scope((primer_one.id, primer_two.id, polymerase.id),
                                 bead_guide + "; Appendix A Table 18")
    wash = graph.input("solid_bead_recovery", "Guide-reference emulsion break and bead wash",
                       MaterialKind.CONDITION)
    recovered = graph.product("solid_recovered_beads", "Recovered bead preparation",
                              MaterialKind.MOLECULAR, state=emulsion.state)
    emulsion_waste = graph.product("solid_emulsion_waste", "Removed emulsion and wash fractions",
                                   MaterialKind.WASTE)
    graph.react("solid_recover", "INFERRED — break the emulsion and recover the bead fraction",
                StepKind.CLEANUP, ((emulsion, InputRole.TEMPLATE), (wash, InputRole.CONDITION)),
                (recovered, emulsion_waste), source=bead_guide)
    graph.discard(emulsion_waste, "Removed emulsion and wash material.")
    enrichment = graph.input("solid_enrichment", "Guide-reference templated-bead enrichment",
                             MaterialKind.SELECTION)
    retained = graph.product("solid_enriched_beads", "Enriched bead-bound library preparation",
                             MaterialKind.MOLECULAR, state=recovered.state)
    other_beads = graph.product("solid_unretained_beads", "Unretained bead fraction", MaterialKind.WASTE)
    graph.react("solid_enrich", "INFERRED — enrich beads carrying amplified templates",
                StepKind.SELECTION, ((recovered, InputRole.TEMPLATE),
                                     (enrichment, InputRole.SELECTION)),
                (retained, other_beads), source=bead_guide)
    graph.discard(other_beads, "Fraction excluded by the reference bead enrichment.")
    end_enzyme = graph.input("solid_end_enzyme", "Guide-reference terminal transferase",
                             MaterialKind.CATALYST)
    end_dutp = graph.input("solid_end_dutp", "Guide-reference dUTP end-modification supply",
                           MaterialKind.MOLECULAR)
    modified_template = Scene()
    modified_template.strand(
        "Bead-bound source reference",
        [*interior_with_ends, Segment("Terminal deoxyuridine", "U", inferred=True)],
        label="Guide-reference 3′ dU on the bead-bound template",
    )
    library = graph.product("library", "Bead-amplified SOLiD mate-pair sequencing preparation",
                            MaterialKind.LIBRARY, state=modified_template, inferred=True)
    graph.react("solid_end_modify", "INFERRED — modify bead-bound template ends for deposition",
                StepKind.TAILING, ((retained, InputRole.TEMPLATE),
                                   (end_enzyme, InputRole.CATALYST),
                                   (end_dutp, InputRole.STRUCTURAL)),
                (library,), source=bead_guide)
    graph.declare_reviewed_scope(
        ("solid_p1_beads", "solid_bead_recovery", "solid_recover", "solid_enrichment",
         "solid_enrich", "solid_end_enzyme", "solid_end_dutp", "solid_end_modify"), bead_guide)
    deposition_source = 'Applied Biosystems SOLiD 3 Plus Instrument Operation Guide PN 4442357A, chapter 2'
    chosen_beads = graph.product("solid_selected_beads", "Guide-reference bead aliquot selected for deposition",
                                 MaterialKind.MOLECULAR, state=library.state, inferred=True)
    unused_beads = graph.product("solid_stored_beads", "Remaining prepared beads in the guide workflow",
                                 MaterialKind.MOLECULAR, state=library.state, inferred=True)
    graph.react("solid_allocate_beads", "INFERRED — allocate prepared beads for slide deposition",
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (chosen_beads, unused_beads),
                changes_molecule=False, source=deposition_source)
    graph.mark_terminal(Terminal(unused_beads.id, Disposition.STORED,
                                 "The guide stores the remainder. The study's amount remains open."))
    slide = graph.input("solid_slide", "Deposition chamber and sequencing slide",
                        MaterialKind.CONDITION, inferred=True, source=deposition_source)
    loaded = graph.product("solid_sequencing_slide", "Guide-reference slide carrying prepared mate-pair beads",
                           MaterialKind.LIBRARY, state=chosen_beads.state, inferred=True)
    graph.react("solid_deposit_beads", "INFERRED — deposit prepared beads onto the sequencing slide",
                StepKind.GENERIC, ((chosen_beads, InputRole.TEMPLATE), (slide, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=deposition_source)
    graph.declare_reviewed_scope(("solid_allocate_beads", "solid_slide", "solid_deposit_beads", loaded.id),
                                 deposition_source)
    graph.sequence(loaded, SequencingPlan(
        acquired_roles=("R2", "F2"), read_lengths={"R2": 25, "F2": 25},
        deposited_reads=(DepositedReadLayout(
            "SRR063392", (("Application read 1", 25), ("Application read 2", 25)),
            "https://www.ncbi.nlm.nih.gov/sra/SRR063392",
        ),),
        read_uses={"R2": "Map independently in color space",
                   "F2": "Map independently in color space"},
        limitation="The matched breast restriction-enzyme sample GSM531008 links SRR063392. "
                   "SRA spot statistics split the 50 bases into two fixed 25-base application "
                   "reads. The RunInfo summary counts zero mated spots. Assigning the "
                   "archived read ordering to R2 or F2 and the occupied read primers remains open."))
    graph.declare_reviewed_scope(
        ("repaired_tags", "mate_pair_linkers", "tag_ligase", ligation_atp.id, "attach_mate_pair_linkers", "linked_tags", "m280", "capture", "bbw_wash", "bw_wash", "neb_wash", "wash_1", "wash_2", "wash_3", "wash_4", "pol_i", "dntps", "nick_translation_condition", "pol_i_treatment",
         "allocate_pcr", "test_p1", "test_p2", "test_mix", "test_mix_components", "test_pcr",
         "production_p1", "production_p2", "production_mix", "production_mix_components", "production_pcr",
         "page_selection", "select_band", "solid_emulsion", "emulsion_pcr", "library"),
        SOURCE,
    )
    graph.add_source_item(SourceItem("solid_protocol", "Exact source mate-pair adaptors and primer geometry",
                                     SOLID_2_PROTOCOL + " The archived guide establishes its own bead-bound "
                                     "nick-translation and library amplification roles. The related 2011 GEO series "
                                     "links this guide explicitly. The defining 2010 Methods name the adapted SOLiD "
                                     "protocol generically. The original study’s exact revision assignment, ordered "
                                     "P1/P2 and primer stocks, and occupied contacts remain open."))
    return graph


def render_page():
    graph = protocol_graph()
    plan = graph.sequencing["solid_sequencing_slide"]
    start = graph.materials["cap_circles"]
    route = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, title, note in (
        ("released_tags", "Release both mate tags using the CAP adaptor recognition sites",
         "EcoP15I recognizes CAGCAG within CAP. The joined mate tags stay with the internal adaptor."),
        ("repaired_tags", "Repair the released mate-pair ends",
         "Both genomic ends remain joined through the same internal biotinylated adaptor."),
        ("linked_tags", "Attach the outer PCR linkers", "The native seals remain unresolved."),
        ("bead_pcr_input", "Capture the internal biotin and process the bound DNA",
         "The captured fragment supplies the bead-bound nick-translation substrate."),
        ("selected_band", "Amplify and recover the 156-base library",
         "The mate tags and their internal junction are still present."),
        ("solid_sequencing_slide", "Prepare bead-bound templates for SOLiD sequencing",
         "The copied template still carries both mate tags and the internal adaptor."),
    ):
        output = graph.materials[key]
        route.react(title, output.state.rows(), name=output.label, note=note)
    return "\n".join([
        head("Methyl-MAPS"), '<main class="wrap"><h1>Methyl-MAPS</h1>',
        '<p><a href="01_source_access.html">Research notes</a></p>', info(SOURCE),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<h3>Read content and handling</h3>',
        table(("SOLiD tag", "Reported bases", "Processing"),
              [(tag, str(plan.read_lengths[tag]), plan.read_uses[tag]) for tag in plan.acquired_roles]),
        info("Mapping reconstructs the pair from two color-space tags on the same "
             "genomic fragment. The matched breast deposit stores two fixed 25-base "
             "fields. Their assignment to R2 and F2 remains open."),
        '<h2>From the CAP-bearing human DNA circle to bead-bound sequencing DNA</h2>',
        workflow_panel(route),
        '<details><summary>Read assignments, archive encoding and source scope</summary>',
        deposited_read_layouts(plan),
        info(plan.limitation), '</details>',
        '<details><summary>Full mate-pair preparation, test PCR and bead handling</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "solid_sequencing_slide")),
        '</details>',
        '<details><summary>Historical guide P1/P2 PCR reference</summary>',
        panel(solid_reference_contacts().rows(),
              caption="INFERRED — P1/P2 PCR contacts on the 2009 SOLiD 3 Plus guide reference"),
        info("The original places test and production PCR after on-bead processing. "
             "The selected amplified library band was recovered before SOLiD acquisition."),
        '</details>',
        "</main>",
    ])


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("The bound fraction supplies the bead washes", graph.steps["wash_1"].inputs[0].material, "retained")
    check("Polymerase treatment uses washed bead-associated DNA",
          graph.steps["pol_i_treatment"].inputs[0].material, "washed_beads")
    check("EcoP15I recognizes the assigned CAP interval before releasing the two tags",
          (graph.materials["cap_circles"].state.strands["top"].segs[1].top,
           graph.producer_of("released_tags").id),
          ("CAGCAG", "release_mate_pair"))
    check("The test PCR product remains a separate analytical fraction",
          graph.terminals["test_assessed"].disposition, Disposition.QC)
    check("Gel recovery retains the same conditional PCR sequence",
          graph.materials["selected_band"].state.strands["top"].segs,
          graph.materials["production_pcr_product"].state.strands["top"].segs)
    check("Bead-bound copies preserve the internal adapter between their two mate tags",
          tuple(p.name for p in graph.materials["solid_sequencing_slide"].state.strands[
              "Bead-bound source reference"].segs[1:4]),
          ("First genomic tag", "T30B biotinylated internal adaptor region", "Opposing genomic tag"))
    check("Private preview has no publication marker", "data-protocol-complete=" in render_page(), False)
    check.report()
