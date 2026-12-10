"""Private G4access Raji library preparation from size-selected DNA."""
from dataclasses import replace
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from adapter_ligation import reported_adapter_end
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from endprep import dA_tailed_scene, repair_and_dA_tail
from pcr import PCRGeometry, PrimerExtension
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, SourceItem, StepKind, Terminal)
import seqprimers as sp


ARTICLE = "Esnault et al. 2023, doi:10.1038/s41588-023-01437-4, Methods: G4access library preparation"
KIT = "NEB E7645/E7103 manual, Version 6.1_5/20, Fig. 1 and §§1–4"
INDEX_REFERENCE = (
    'https://www.neb.com/en/-/media/nebus/files/manuals/manuale7335.pdf',
    'NEB E7335/E7500/E7710/E7730, Version 8.0_6/24, pp. 5–6',
)


READ1_THROUGH = 'AGATCGGAAGAGCACACGTCTGAACTCCAGTCA'
READ2_THROUGH = 'AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT'
READ1_EXTENSION = 'CATCACGA'
READ2_EXTENSION = 'AGATCTCGGTGG'
SRA_STATISTICS = (
    ('SRR16700957', '75.59 ± 0.75', '75.63 ± 1.15'),
    ('SRR16700958', '75.57 ± 0.78', '75.61 ± 1.18'),
)
REFERENCE_READ_PRIMERS = (
    replace(sp.TRUSEQ['R1'], min_anneal=len(READ2_THROUGH)),
    replace(sp.TRUSEQ['R2'], min_anneal=len(READ1_THROUGH) + 1),
)
REFERENCE_PCR_PRIMERS = (
    ('NEBNext Universal PCR Primer', 'AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT'),
    ('NEBNext Index 1 Primer', 'CAAGCAGAAGACGGCATACGAGATCGTGATGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT'),
)


def reference_read_contacts(library):
    """Standard contacts on the conditional read-through-derived duplex."""
    return tuple(
        PrimerExtension(Construct(library.strands[strand].segs, name=f'Reference {primer.role} template'),
                        Construct([Segment(primer.name, primer.seq, inferred=True)]),
                        primer.min_anneal,
                        f'{primer.role} primer reference pairs across the reciprocal mate’s '
                        'read-through-derived interval and points into the fragment.')
        for primer, strand in zip(REFERENCE_READ_PRIMERS, ('bottom', 'top'), strict=True)
    )


def reference_pcr_contacts(recovered):
    """Compatibility of later vendor oligos with the inferred ligation intervals."""
    return tuple(
        PrimerExtension(Construct(recovered.strands[strand].segs),
                        Construct([Segment(name, sequence, inferred=True)]),
                        len(observed), f'{name} has a compatible terminal contact. '
                        'The contact is conditional on the inferred precursor.')
        for (name, sequence), strand, observed in zip(
            REFERENCE_PCR_PRIMERS, ('opposite joined DNA', 'joined DNA'),
            (READ2_THROUGH, READ1_THROUGH), strict=True)
    )


def protocol_graph():
    graph = ProtocolGraph("G4access Raji workflow — size-selected DNA to paired reads",
                          authority=ARTICLE, representation="published_instance")
    digest_source = (
        "G4access Methods in the HAL-deposited article copy, human-cell MNase digestion "
        "and short-fragment size selection"
    )
    cells = graph.input("raji_cells", "Raji cells in the selected mammalian digestion condition",
                       MaterialKind.BIOLOGICAL, source=digest_source, primary=True)
    detergent = graph.input("permeabilization_buffer", "NP-40 permeabilization buffer",
                           MaterialKind.CONDITION, source=digest_source)
    permeabilized = graph.product("permeabilized_raji", "Permeabilized Raji preparation",
                                 MaterialKind.BIOLOGICAL)
    graph.react("permeabilize_raji", "Permeabilize the Raji cells before digestion",
                StepKind.PERMEABILIZATION,
                ((cells, InputRole.TEMPLATE), (detergent, InputRole.CONDITION)),
                (permeabilized,), source=digest_source)
    mnase = graph.input("digest_mnase", "Micrococcal nuclease at the selected titration point",
                       MaterialKind.CATALYST, source=digest_source)
    digestion_buffer = graph.input("mnase_reaction_buffer", "Calcium-containing MNase reaction buffer",
                                  MaterialKind.CONDITION, source=digest_source)
    digesting = graph.product("active_mnase_digest", "Raji chromatin digest before quenching",
                              MaterialKind.MOLECULAR)
    graph.react("digest_raji_chromatin", "Fragment the accessible chromatin with MNase",
                StepKind.FRAGMENTATION,
                ((permeabilized, InputRole.TEMPLATE), (mnase, InputRole.CATALYST),
                 (digestion_buffer, InputRole.CONDITION)), (digesting,), source=digest_source)
    edta = graph.input("mnase_stop_edta", "EDTA stop on ice",
                      MaterialKind.CONDITION, source=digest_source)
    stopped = graph.product("quenched_mnase_digest", "Raji chromatin digest after the EDTA stop",
                           MaterialKind.MOLECULAR)
    graph.react("stop_mnase", "Stop the MNase reaction on ice with EDTA", StepKind.QUENCHING,
                ((digesting, InputRole.TEMPLATE), (edta, InputRole.CONDITION)), (stopped,),
                source=digest_source)
    lysis = graph.input("digest_sds_lysis_buffer", "SDS lysis buffer added to the stopped digest",
                       MaterialKind.CONDITION, source=digest_source)
    digest_start = graph.product(
        "stopped_mnase_digest", "Raji MNase digest stopped with EDTA and carried in SDS lysis buffer",
        MaterialKind.MOLECULAR, source=digest_source)
    graph.react("add_digest_sds", "Suspend the stopped digest in SDS lysis buffer",
                StepKind.GENERIC, ((stopped, InputRole.TEMPLATE), (lysis, InputRole.CONDITION)),
                (digest_start,), changes_molecule=False, source=digest_source)
    graph.declare_reviewed_scope(
        (cells.id, detergent.id, "permeabilize_raji", mnase.id, digestion_buffer.id,
         "digest_raji_chromatin", edta.id, "stop_mnase", lysis.id, "add_digest_sds"),
        digest_source)
    water = graph.input("digest_dilution_water", "Water added to dilute SDS",
                        MaterialKind.CONDITION, source=digest_source)
    diluted_digest = graph.product("diluted_mnase_digest", "Raji digest after SDS dilution",
                                   MaterialKind.MOLECULAR)
    graph.react("dilute_digest_sds", "Dilute the SDS before the enzymatic workup",
                StepKind.GENERIC, ((digest_start, InputRole.TEMPLATE), (water, InputRole.CONDITION)),
                (diluted_digest,), changes_molecule=False, source=digest_source)
    rnase = graph.input("digest_rnase_a", "Thermo Fisher RNase A, EN0531",
                        MaterialKind.CATALYST, source=digest_source)
    after_rnase = graph.product("digest_after_rnase", "RNase-treated Raji MNase digest",
                                MaterialKind.MOLECULAR)
    graph.react("treat_digest_rna", "Treat the diluted digest with RNase A", StepKind.DIGESTION,
                ((diluted_digest, InputRole.TEMPLATE), (rnase, InputRole.CATALYST)),
                (after_rnase,), source=digest_source)
    prok = graph.input("digest_proteinase_k", "Euromedex proteinase K, 09-0911",
                       MaterialKind.CATALYST, source=digest_source)
    lysate = graph.product("raji_lysate", "Raji MNase digest after RNase and proteinase K treatment",
                           MaterialKind.MOLECULAR, source=digest_source)
    graph.react("treat_digest_protein", "Complete the lysis with proteinase K",
                StepKind.DEPROTEINIZATION, ((after_rnase, InputRole.TEMPLATE),
                                           (prok, InputRole.CATALYST)),
                (lysate,), source=digest_source)
    graph.declare_reviewed_scope((digest_start.id, water.id, "dilute_digest_sds", rnase.id,
                                  "treat_digest_rna", prok.id, "treat_digest_protein"),
                                 digest_source)
    sizing = graph.product("digest_sizing_aliquot", "125 µL MNase digest for quality control",
                           MaterialKind.QC)
    production = graph.product("digest_retained", "Digest retained for short-fragment isolation",
                               MaterialKind.MOLECULAR)
    graph.react("allocate_digest_sizing", "Separate a digest aliquot for quality control",
                StepKind.SPLIT, ((lysate, InputRole.TEMPLATE),), (production, sizing),
                source=digest_source)
    qc_cleanup = graph.input("digest_qc_cleanup", "QIAquick PCR Purification Kit",
                             MaterialKind.SELECTION, source=digest_source)
    purified_sizing = graph.product("purified_digest_sizing", "Cleaned digest QC portion",
                                    MaterialKind.QC)
    sizing_waste = graph.product("digest_qc_cleanup_waste", "Removed QC cleanup material",
                                 MaterialKind.WASTE)
    graph.react("clean_digest_sizing", "Clean up the digest quality-control aliquot",
                StepKind.CLEANUP, ((sizing, InputRole.TEMPLATE), (qc_cleanup, InputRole.SELECTION)),
                (purified_sizing, sizing_waste), source=digest_source)
    graph.discard(sizing_waste, "Removed from the analytical aliquot during column cleanup.")
    qc_method = graph.input(
        "digest_qc_method", "Agarose gel and high-sensitivity Bioanalyzer",
        MaterialKind.CONDITION, source=digest_source)
    sized_digest = graph.product("digest_qc_result", "Assayed MNase digest aliquot", MaterialKind.QC)
    graph.react("verify_digest_size", "Check the MNase digest profile",
                StepKind.GENERIC, ((purified_sizing, InputRole.TEMPLATE), (qc_method, InputRole.CONDITION)),
                (sized_digest,), changes_molecule=False, source=digest_source)
    graph.mark_terminal(Terminal(sized_digest.id, Disposition.QC,
                                 "Digest quality-control material stays outside the library."))
    extraction = graph.input("digest_extraction", "Phenol–chloroform and ethanol workup",
                             MaterialKind.CONDITION, source=digest_source)
    digest = graph.product(
        "purified_digest", "Phenol–chloroform-purified Raji MNase digest",
        MaterialKind.MOLECULAR, source=digest_source)
    digest_waste = graph.product("digest_extraction_waste", "Removed digest workup material",
                                 MaterialKind.WASTE)
    graph.react("purify_digest", "Purify DNA from the retained digest", StepKind.CLEANUP,
                ((production, InputRole.TEMPLATE), (extraction, InputRole.CONDITION)),
                (digest, digest_waste), source=digest_source)
    graph.discard(digest_waste, "Removed during extraction and precipitation.")
    gel = graph.input("size_selection_gel", "Polyacrylamide size selection",
                      MaterialKind.SELECTION, source=ARTICLE)
    excised = graph.product("excised_gel", "Excised gel containing the 0–100 bp DNA fraction",
                            MaterialKind.MOLECULAR)
    other_gel = graph.product("other_gel", "Unselected gel material", MaterialKind.WASTE)
    graph.react("select_gel", "Excise the short-fragment fraction from the gel",
                StepKind.SELECTION, ((digest, InputRole.TEMPLATE), (gel, InputRole.SELECTION)),
                (excised, other_gel), source=ARTICLE)
    graph.discard(other_gel, "Unselected gel material stays outside the library preparation.")
    filter_ = graph.input("spin_filter", "Spin filter after aqueous gel elution",
                          MaterialKind.SELECTION, source=ARTICLE)
    eluate = graph.product("gel_eluate", "Recovered short-fragment DNA eluate",
                           MaterialKind.MOLECULAR)
    solid = graph.product("gel_residue", "Retained gel and filter material", MaterialKind.WASTE)
    graph.react("recover_gel_eluate", "Elute the DNA and separate it from the gel",
                StepKind.CLEANUP, ((excised, InputRole.TEMPLATE), (filter_, InputRole.SELECTION)),
                (eluate, solid), source=ARTICLE)
    graph.discard(solid, "Gel-associated material excluded from the selected eluate.")
    precipitant = graph.input("precipitant", "Isopropanol and linear acrylamide workup",
                              MaterialKind.CONDITION, source=ARTICLE)
    recovered_fragments = graph.product("recovered_fragments", "Recovered short-fragment DNA stock",
                                        MaterialKind.MOLECULAR)
    precipitation_waste = graph.product("precipitation_waste", "Unretained workup fraction",
                                        MaterialKind.WASTE)
    graph.react("precipitate_fragments", "Recover short-fragment DNA from the eluate",
                StepKind.CLEANUP,
                ((eluate, InputRole.TEMPLATE), (precipitant, InputRole.CONDITION)),
                (recovered_fragments, precipitation_waste), source=ARTICLE)
    graph.discard(precipitation_waste, "Outside the recovered DNA preparation.")
    sizing_aliquot = graph.product("fragment_sizing_aliquot", "Short-fragment Bioanalyzer aliquot",
                                   MaterialKind.QC)
    library_stock = graph.product("fragment_library_stock", "Recovered short-fragment DNA available for library prep",
                                  MaterialKind.MOLECULAR)
    graph.react("allocate_fragment_sizing", "Separate a portion to verify fragment size",
                StepKind.SPLIT, ((recovered_fragments, InputRole.TEMPLATE),),
                (library_stock, sizing_aliquot), source=ARTICLE)
    analyzer = graph.input("fragment_analyzer", "Bioanalyzer for size-selection verification",
                           MaterialKind.CONDITION, source=ARTICLE)
    sized = graph.product("fragment_sizing_result", "Assayed short-fragment sizing aliquot",
                          MaterialKind.QC)
    graph.react("verify_fragment_size", "Verify the size-selected DNA on a Bioanalyzer",
                StepKind.GENERIC, ((sizing_aliquot, InputRole.TEMPLATE),
                                   (analyzer, InputRole.CONDITION)), (sized,),
                changes_molecule=False, source=ARTICLE)
    graph.mark_terminal(Terminal(sized.id, Disposition.QC, "Analytical material outside the library."))
    selection_basis = graph.input(
        "titration_selection", "Selected digest with approximately 30% mononucleosomal fraction; targeted qPCR comparison",
        MaterialKind.CONDITION, source=ARTICLE)
    size_selected = graph.product("size_selected", "50 ng of purified 0–100 bp Raji MNase fragments",
                                  MaterialKind.MOLECULAR, source=ARTICLE)
    unused = graph.product("unused_fragments", "Unallocated short-fragment stock",
                           MaterialKind.MOLECULAR)
    graph.react("allocate_library", "Select 50 ng of recovered short fragments for library preparation",
                StepKind.SPLIT, ((library_stock, InputRole.TEMPLATE), (selection_basis, InputRole.CONDITION)),
                (size_selected, unused), source=ARTICLE)
    graph.mark_terminal(Terminal(unused.id, Disposition.UNRESOLVED, "Remainder amount and fate unassigned."))
    graph.declare_reviewed_scope(
        (lysate.id, "allocate_digest_sizing", qc_cleanup.id, "clean_digest_sizing",
         qc_method.id, "verify_digest_size",
         extraction.id, "purify_digest", "size_selection_gel", "select_gel", "spin_filter",
         "recover_gel_eluate", "precipitant", "precipitate_fragments", "allocate_fragment_sizing",
         "fragment_analyzer", "verify_fragment_size", "titration_selection"), digest_source)
    kit = graph.input("kit", "NEBNext Ultra II DNA E7645S End Prep Enzyme Mix",
                      MaterialKind.CATALYST, source=KIT)
    end_prep_buffer = graph.input("end_prep_buffer", "NEBNext Ultra II End Prep Reaction Buffer",
                                  MaterialKind.CONDITION, source=KIT)
    insert = Construct([Segment("size-selected genomic duplex", "N" * 24, placeholder=True)])
    product = graph.product(
        "end_prepped", "Polished genomic duplex with opposed 3′ dA overhangs",
        MaterialKind.MOLECULAR,
        state=dA_tailed_scene(repair_and_dA_tail(insert)),
        source=KIT)
    graph.react(
        "end_prep", "INFERRED — repaired strands gain a 3′ dA at each end",
        StepKind.END_REPAIR,
        ((size_selected, InputRole.TEMPLATE), (kit, InputRole.CATALYST),
         (end_prep_buffer, InputRole.CONDITION)),
        (product,), source=ARTICLE)
    geometry = reported_adapter_end(
        "Compatible Illumina adapter", kind="cohesive", polarity="3-prime", terminal_sequence="T",
        substrate_scenes=(product.state,), inferred=True,
        statement="The published Methods ligate Illumina-compatible adapters after dA-tailing. "
                  "The named kit guide illustrates a matching 3′ dT donor end. Exact study adapter "
                  "bodies and any requirement for USER opening remain unresolved.")
    adapter = graph.input("adapter", "Study Illumina-compatible ligation adapter; stock unassigned",
                          MaterialKind.ADAPTER, source=ARTICLE, inferred=True, state=geometry.scenes[0])
    donor, = adapter.state.overhangs
    geometry = replace(geometry, contact_pairs=tuple(
        (donor, recipient) for recipient in product.state.overhangs
    ))
    ligation_mix = graph.input("ligation_mix", "Conditional E7645S Ligation Master Mix",
                               MaterialKind.MOLECULAR, inferred=True, source=KIT)
    ligase = graph.product("ligase", "Catalytic contribution in the Ligation Master Mix",
                           MaterialKind.CATALYST)
    reaction_medium = graph.product("ligation_medium", "Medium in the same Ligation Master Mix",
                                    MaterialKind.CONDITION)
    graph.react("ligation_mix_inventory", "INFERRED — identify Ligation Master Mix contributions",
                StepKind.GENERIC, ((ligation_mix, InputRole.TEMPLATE),),
                (ligase, reaction_medium), changes_molecule=False, source=KIT)
    enhancer = graph.input("ligation_enhancer", "Separate kit Ligation Enhancer",
                           MaterialKind.CONDITION, inferred=True, source=KIT)
    graph.declare_reviewed_scope((ligation_mix.id, "ligation_mix_inventory", enhancer.id), KIT)
    insert_end, dA = product.state.strands["top"].segs
    left_adapter = Segment("Complement of the observed R2 adapter interval",
                           revcomp(READ2_THROUGH[1:]), inferred=True)
    right_adapter = Segment("Observed R1 adapter interval after the junction A",
                            READ1_THROUGH[1:], inferred=True)
    right_dT = geometry.scenes[0].strands["adapter"].segs[-1]
    left_dT = replace(right_dT, name="Inferred left adapter dT")
    left_dA = product.state.strands["bottom"].segs[-1]
    right_adapter_complement, left_adapter_complement = complement_segments(
        [left_adapter, right_adapter])
    ligated_state = Scene()
    ligated_state.strand("joined DNA", [left_adapter, left_dT, insert_end, dA, right_adapter],
                         label="INFERRED — selected molecule with two sealed ends")
    opposite_insert = product.state.strands["bottom"].segs[0]
    ligated_state.anneal("opposite joined DNA",
                         [right_adapter_complement, right_dT, opposite_insert, left_dA,
                          left_adapter_complement],
                         to="joined DNA", pair=(right_dT.name, dA.name),
                         label="INFERRED — complementary strand of the selected molecule")
    for strand, boundaries in (
        ("joined DNA", ((left_dT.name, insert_end.name), (dA.name, right_adapter.name))),
        ("opposite joined DNA", ((right_dT.name, opposite_insert.name),
                                 (left_dA.name, left_adapter_complement.name))),
    ):
        for before, after in boundaries:
            ligated_state.junction(strand, before, after, "Conditional ligation seal")
    ligated_state.note("joined DNA", "Both adapter read-through intervals recur in SRR16700957. "
                                    "Their placement on the ligated precursor and the origin of "
                                    "each boundary A are inferred from the end preparation. "
                                    "Complete adapter orders and occupied ends remain open.")
    ligated = graph.product("ligated", "Adapter-ligated genomic DNA and possible unligated material",
                            MaterialKind.MOLECULAR, state=ligated_state, source=ARTICLE)
    graph.react("ligate", "INFERRED — compatible adapters seal both fragment ends",
                StepKind.LIGATION,
                ((product, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST), (reaction_medium, InputRole.CONDITION),
                 (enhancer, InputRole.CONDITION)), (ligated,), source=ARTICLE, geometry=geometry)
    beads = graph.input("cleanngs", "CleanNGS CNGS-0050 at the source 2:1 bead:DNA ratio",
                        MaterialKind.SELECTION, source=ARTICLE)
    recovered = graph.product("recovered", "Recovered adapter-ligated DNA for library PCR",
                              MaterialKind.MOLECULAR, state=ligated_state, source=ARTICLE)
    waste = graph.product("ligation_cleanup_waste", "Physically separated CleanNGS fractions",
                          MaterialKind.WASTE, source=ARTICLE)
    graph.react("ligation_cleanup", "Cleaned, ligated DNA goes to PCR", StepKind.CLEANUP,
                ((ligated, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (recovered, waste), source=ARTICLE)
    graph.discard(waste, "Source physical cleanup. Exact molecule classes and recovery remain open.")
    master = graph.input("pcr_master", "Ultra II Q5 Master Mix specified by the named kit",
                         MaterialKind.MOLECULAR, source=KIT, inferred=True)
    enzyme = graph.product("pcr_polymerase", "Polymerase contribution in Ultra II Q5 Master Mix",
                           MaterialKind.CATALYST)
    bases = graph.product("pcr_nucleotides", "Nucleotides from the same PCR master mix",
                          MaterialKind.MOLECULAR)
    buffer = graph.product("pcr_buffer", "Buffer from the same PCR master mix",
                           MaterialKind.CONDITION)
    graph.react("pcr_mix_roles", "Identify contributions within the Ultra II Q5 Master Mix",
                StepKind.GENERIC, ((master, InputRole.TEMPLATE),), (enzyme, bases, buffer),
                changes_molecule=False, source=KIT)
    forward = graph.input("forward", "PCR forward primer contribution; stock unassigned",
                          MaterialKind.OLIGO)
    reverse = graph.input("reverse", "PCR reverse primer contribution; stock unassigned",
                          MaterialKind.OLIGO)
    copied_join = [replace(part, inferred=True)
                   for part in recovered.state.strands["joined DNA"].segs]
    multiplex_index = feature(
        'g4access.raji_dmsorep1.candidate_i7', 'sample_index', 'fixed',
        note='Inferred i7 placement from SRR16700957 read-through. Acquisition is unassigned.',
    )
    library_view = Scene.duplex(
        [Segment('Complement of the observed P5-side extension', revcomp(READ2_EXTENSION),
                 inferred=True), *copied_join,
         Segment('Observed outer SBS12 base', READ1_EXTENSION[0], inferred=True),
         Segment('Candidate six-base i7 interval', READ1_EXTENSION[1:-1],
                 inferred=True, feature=multiplex_index),
         Segment('First observed P7-side base', READ1_EXTENSION[-1], inferred=True)],
        label="INFERRED — amplified duplex with both conditional adapter boundaries",
    )
    library_view.junction("top", left_dT.name, insert_end.name, "Copied left ligation boundary")
    library_view.junction("top", dA.name, right_adapter.name, "Copied right ligation boundary")
    library_view.note("top", "The observed outer intervals extend the amplified read-through "
                             "reference only. Complete oligo orders and native occupancy remain open.")
    amplified = graph.product("amplified", "Amplified DNA and PCR reaction companions",
                              MaterialKind.MOLECULAR, state=library_view)
    graph.react("pcr", "PCR copies the adapter-bearing DNA", StepKind.PCR,
                ((recovered, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (enzyme, InputRole.CATALYST),
                 (bases, InputRole.NUCLEOTIDES), (buffer, InputRole.CONDITION)),
                (amplified,), source=ARTICLE,
                geometry=PCRGeometry.unavailable(
                    recovered.state, reason="The recovered ligation is the study PCR template. "
                    "The study specifies CleanNGS recovery before eight PCR cycles. NEB v6.1_5/20 "
                    "steps 2.5–2.6 call for USER only with the NEBNext adapter route. "
                    "The E7645S number leaves the adapter choice, its opening requirement, contacts "
                    "and index geometry unresolved."))
    final_beads = graph.input("final_beads", "Post-PCR bead cleanup at 0.8:1",
                              MaterialKind.SELECTION, source=ARTICLE)
    library = graph.product("library", "Final cleaned Raji G4access DNA library",
                            MaterialKind.LIBRARY, state=amplified.state)
    excluded = graph.product("final_cleanup_waste", "Physically excluded post-PCR fraction",
                             MaterialKind.WASTE)
    graph.react("final_cleanup", "The cleaned DNA library reaches sequencing",
                StepKind.CLEANUP, ((amplified, InputRole.TEMPLATE),
                                   (final_beads, InputRole.SELECTION)),
                (library, excluded), source=ARTICLE)
    graph.discard(excluded, "Study cleanup removes free adapters; exact carryover remains open.")
    graph.declare_reviewed_scope(
        ("allocate_library", adapter.id, "ligate", beads.id,
         "ligation_cleanup", forward.id, reverse.id, "pcr"),
        ARTICLE + ". The source assigns the fragment input, compatible adapter use, "
        "physical workup and PCR, with actual primer and adapter orders unassigned.")
    graph.declare_reviewed_scope((master.id, "pcr_mix_roles"),
                                  KIT + ", PCR enrichment components; conditional kit representation")
    platform = graph.input("nextseq", "Illumina NextSeq 500 (selected Raji branch)",
                           MaterialKind.CONDITION, source=ARTICLE)
    acquired = graph.product("raji_library_at_acquisition", "Recovered Raji library at NextSeq acquisition",
                             MaterialKind.LIBRARY, state=library.state, source=ARTICLE)
    graph.react("submit_raji_library", "Submit the recovered Raji library for sequencing",
                StepKind.GENERIC, ((library, InputRole.TEMPLATE), (platform, InputRole.CONDITION)),
                (acquired,), changes_molecule=False, source=ARTICLE)
    graph.declare_reviewed_scope((final_beads.id, "final_cleanup"),
                                  ARTICLE + ", post-PCR cleanup")
    graph.declare_reviewed_scope((platform.id, "submit_raji_library", acquired.id),
                                  ARTICLE + "; matched Raji DMSO archive records")
    graph.sequence(acquired, SequencingPlan(
        acquired_roles=("Read 1", "Read 2"),
        read_lengths={"Read 1": 75, "Read 2": 75},
        read_uses={
            "Read 1": "Genomic sequence from one end of the selected fragment. Human reads align to hg19.",
            "Read 2": "Genomic sequence from the opposite end. The alignment supports G4access peak calling.",
        },
        limitation="Published Raji NextSeq 500 paired 75-base acquisition. The supplementary "
                   "methods report MACS2 peak calling from the paired alignments. Raji DMSO "
                   "replicates GSM5665731 (SRR16700957) and GSM5665732 (SRR16700958) "
                   "are paired NextSeq 500 deposits with variable mate lengths. "
                   "Native sequencing primer occupancy and index acquisition remain unassigned."))
    graph.declare_reviewed_scope(("kit", "end_prep_buffer", "end_prep"),
                                 ARTICLE + "; " + KIT + ", End Prep component list")
    graph.add_source_item(SourceItem(
        "open", "Study adapter and PCR oligo choice",
        "The E7645S library preparation kit is distinct from the separately supplied adapter and index oligos. Exact ligating arms, primer contacts, "
        "index acquisition and the native sequencing contacts remain open. Supplementary Table S2 "
        "covers synthesis experiments. SRR16700957 supports both proximal sequenced intervals. "
        "Both TruSeq reference read contacts pair on the inferred amplified duplex, and the "
        "distal R1 read-through supports a candidate six-base i7 interval compatible with "
        "NEBNext Index 1. The archived study does not assign that catalogue stock. Remaining oligo "
        "bodies, distal termini, loaded index recipe and native primer occupancy remain open."))
    return graph


PAGE_FILE = 'g4access.html'


def render_page():
    from chemdraw import panel, workflow_from_protocol_graph, workflow_panel
    from page import head, info

    graph = protocol_graph()
    title = 'G4access Raji library preparation'
    endpoint = 'raji_library_at_acquisition'
    plan = graph.sequencing[endpoint]
    library = graph.materials[endpoint].state
    contacts = reference_read_contacts(library)
    archive_rows = ''.join(
        f'<tr><td><a href="https://www.ncbi.nlm.nih.gov/sra/{run}">{run}</a></td>'
        f'<td>{forward}</td><td>{reverse}</td></tr>'
        for run, forward, reverse in SRA_STATISTICS
    )
    return "\n".join((
        head(title),
        '<main class="wrap"><h1>' + title + '</h1>',
        '<p><a href="01_g4access.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        info('Read 1 and Read 2 map opposite ends of the same short MNase-derived '
             'fragment. The paired alignments support peak calling for the selected '
             'Raji sample. The study reports 75 bases per mate on NextSeq 500. '
             'The matched deposits contain variable-length mates.'),
        sp.diagram(Construct(library.strands['top'].segs),
                   (*REFERENCE_READ_PRIMERS, sp.TRUSEQ['I1']),
                   caption='INFERRED — paired genomic read directions on the '
                           'read-through-derived reference and a candidate i7 direction.'),
        info('Read-through supports a candidate six-base sample index in '
             'SRR16700957. Its surrounding sequence fits NEBNext Index 1. '
             'The study primer order and acquisition of an index read remain unassigned.'),
        '<h2>From the selected short fragments to the recovered Raji library</h2>',
        info('Gel selection supplies the 0–100 bp fraction. The illustrated '
             'ligation boundaries use the prior adapter read-through from '
             'Raji DMSO run SRR16700957 and the reported dA-tailing step. '
             'Complete adapter and PCR primer orders remain open.'),
        workflow_panel(workflow_from_protocol_graph(graph, 'library', stop_steps={'allocate_library'})),
        '<details><summary>Reported read settings and matched deposits</summary>',
        sp.read_spec_table((
            sp.read_spec('Read 1', plan.read_lengths['Read 1'], 'Genomic sequence from one fragment end', 'include'),
            sp.read_spec('Read 2', plan.read_lengths['Read 2'], 'Genomic sequence from the opposite end', 'include'),
        ), plan.limitation),
        '<p>Deposited lengths are shown as mean ± standard deviation in bases.</p>',
        '<div class="tw"><table><tr><th>Run</th><th>Read 1</th><th>Read 2</th></tr>'
        + archive_rows + '</table></div></details>',
        '<details><summary>Full retained digest and library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, endpoint)),
        '</details>',
        '<details><summary>Conditional TruSeq sequencing primer contacts</summary>',
        *(panel(contact.rows(), caption=contact.statement) for contact in contacts),
        info('Illumina’s reference primer sequences pair to the inferred recovered duplex. '
             'The loaded primer stocks and native occupancy remain unassigned.'),
        '</details>',
        '<details><summary>NEBNext PCR primer compatibility</summary>',
        *(panel(contact.rows(), caption=contact.statement)
          for contact in reference_pcr_contacts(graph.materials['recovered'].state)),
        f'<p>The guide reports a terminal phosphorothioate bond on each primer. '
        f'These checks use their base sequence. The guide postdates the study. '
        f'<a href="{INDEX_REFERENCE[0]}">{INDEX_REFERENCE[1]}</a></p>',
        '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check

    check = Check()
    graph = protocol_graph()
    prepared = graph.materials["end_prepped"].state
    check("Both physical strands carry an opposed 3′ dA overhang",
          {(end.strand, end.polarity, prepared.strands[end.strand].segs[-1].top) for end in prepared.ligation_ends},
          {("top", "3-prime", "A"), ("bottom", "3-prime", "A")})
    check("PCR uses the recovered ligation", graph.steps["pcr"].inputs[0].material, "recovered")
    recovered = graph.materials["recovered"].state
    copy = graph.materials["amplified"].state
    check("The reference copy retains both ligation boundaries from the PCR template",
          tuple((part.name, part.top) for part in copy.strands["top"].segs[1:-3]),
          tuple((part.name, part.top) for part in recovered.strands["joined DNA"].segs))
    check("Acquisition uses the post-PCR cleanup output",
          tuple(port.material for port in graph.steps["submit_raji_library"].inputs
                if port.role is InputRole.TEMPLATE), ("library",))
    check("The sequencing terminal retains the cleanup state",
          graph.materials["raji_library_at_acquisition"].state is graph.materials["library"].state, True)
    check('Both reference read contacts match across the entire read-through-derived arm',
          tuple(binding.anneal_nt for binding in reference_read_contacts(copy)),
          (len(READ2_THROUGH), len(READ1_THROUGH) + 1))
    check('Variable deposited lengths leave the fixed archive-read schema empty',
          graph.sequencing['raji_library_at_acquisition'].deposited_reads, ())
    check('Candidate vendor primers agree with both mate-specific extended read-throughs',
          tuple(revcomp(sequence)[:len(observed)] for (_, sequence), observed in zip(
              REFERENCE_PCR_PRIMERS,
              (READ2_THROUGH + READ2_EXTENSION, READ1_THROUGH + READ1_EXTENSION),
              strict=True)),
          (READ2_THROUGH + READ2_EXTENSION, READ1_THROUGH + READ1_EXTENSION))
    check("Selected library model remains private", bool(graph.publication_problems()), True)
    check.report()


if __name__ == "__main__":
    selftest()
