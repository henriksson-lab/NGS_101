"""Private DNTR-seq model of the paired mammalian library inputs."""

from copy import deepcopy
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))

from chemdraw import Construct, Scene, Segment, complement_segments, feature, panel, workflow_from_protocol_graph, workflow_panel
from pcr import PCRGeometry, PrimerExtension, PCRStrandContact, StrandPCRGeometry
from nextera import ADAPTOR_S5, ADAPTOR_S7, ME, ME_RC, S5, S7, TAGMENTATION_GAP
from protocol_graph import (
    DepositedReadLayout,
    Disposition,
    InputRole,
    MaterialKind,
    ProtocolGraph,
    SequencingPlan,
    SourceCoverage,
    SourceItem,
    StepKind,
    Terminal,
)

SOURCE = 'Zachariadis et al. Molecular Cell (2020), STAR Methods pp. e2–e3'
PAPER = "https://www.researchgate.net/publication/346252820_A_Highly_Scalable_Method_for_Joint_Whole-Genome_Sequencing_and_Gene-Expression_Profiling_of_Single_Cells"
DETAILED_V1 = "https://www.protocols.io/view/direct-nuclear-tagmentation-and-rna-sequencing-dnt-bdthi6j6.pdf"
QUANT_SOURCE = "DNTR-seq Version 1, 2020-03-20, steps 18–20, DOI 10.17504/protocols.io.bdthi6j6"
TABLE_S4 = 'https://ars.els-cdn.com/content/image/1-s2.0-S1097276520306559-mmc5.xlsx'
INDEX_SOURCE = ('Published Table S4, plate 2 well A13. Author DNTRseq DNA and RNA filename '
                'manifests, inferred from the matching sample ordinal S577.')
ARCHIVE_SOURCE = 'GSE144296 untreated HCT116 well VZA01702.A13, matched GEO and SRA records'
DNA_RUN = 'SRR12862603'
RNA_RUN = 'SRR12861158'
PAGE_FILE = 'dntr-seq.html'


def adapter_loading_view():
    scene = Scene()
    for label, sequence in (('ME-A', ADAPTOR_S5), ('ME-B', ADAPTOR_S7)):
        handle = Segment(label + ' handle', sequence[:-len(ME)])
        end = Segment(label + ' mosaic end', ME)
        partner = Segment(label + ' ME-Rev partner', ME_RC)
        scene.strand(label, [handle, end])
        scene.anneal(label + ' loaded duplex', [partner], to=label,
                     pair=(partner.name, end.name), mod5='phosphate')
    scene.note('ME-A loaded duplex', 'Separate ME-A and ME-B adapter duplexes')
    scene.blank('ME-B')
    return scene


def tagmentation_view(molecule='genomic'):
    core = Segment(f'Shared {molecule} interval', 'X' * 24, placeholder=True)
    other, = complement_segments([core])
    left = Segment('Left target stagger', 'X' * TAGMENTATION_GAP, placeholder=True)
    right = Segment('Right target stagger', 'X' * TAGMENTATION_GAP, placeholder=True)
    me_a = Segment('Transferred ME-A', ADAPTOR_S5, inferred=True)
    me_b = Segment('Transferred ME-B', ADAPTOR_S7, inferred=True)
    scene = Scene()
    scene.strand('left-tagged strand', [me_a, left, core], label='Selected ME-A/ME-B product')
    scene.anneal('right-tagged strand', [me_b, right, other], to='left-tagged strand',
                 pair=(other.name, core.name), label='Complementary genomic strand')
    scene.junction('left-tagged strand', me_a.name, left.name, 'Inferred genomic junction')
    scene.junction('right-tagged strand', me_b.name, right.name, 'Inferred genomic junction')
    scene.note('left-tagged strand', 'Opposing 9-nt target staggers precede PCR. The drawn '
               'end combination is one representative fragment.')
    return scene


def filled_tag_view(tagged):
    """Keep the original transferred strands and extend their recessed 3′ ends."""
    left = tagged.strands['left-tagged strand']
    right = tagged.strands['right-tagged strand']
    view = Scene()
    view.strand(left.name, [*left.segs, *complement_segments(right.segs[:2])],
                label='INFERRED — extended ME-A-bearing strand')
    view.anneal(right.name, [*right.segs, *complement_segments(left.segs[:2])], to=left.name,
                pair=(right.segs[-1].name, left.segs[-1].name),
                label='INFERRED — extended ME-B-bearing strand')
    view.note(left.name, 'The initial polymerase hold can extend across the opposite '
                         'stagger and transferred mosaic end and handle.')
    return view


def index_primers():
    """Use the printed eight-base intervals with inferred standard-handle contacts."""
    orders = (('N213', 'CAACCTTG', 'Index 1', S7), ('S317', 'CAGCAGTT', 'Index 2', S5))
    return tuple(
        Construct([
            Segment('Unassigned 5′ primer sequence', 'XXX...XXX', placeholder=True),
            Segment(name, bases, inferred=True, feature=feature(f'dntr.{name.lower()}', 'sample_index', 'fixed',
                                                                 note=f'{role}, inferred well assignment')),
            Segment('Inferred 3′ contact', handle, inferred=True),
        ], name=name)
        for name, bases, role, handle in orders
    )


def indexed_view(geometry):
    # Copy from the first checked contact and then copy its opposite arm.
    index1, index2 = geometry.bindings()
    first_copy = index1.product('Inferred first indexed copy')
    second_copy = PrimerExtension(
        first_copy, index2.primer, index2.anneal_nt,
        'The opposite index primer contacts the transferred handle copied into the first daughter.',
    ).product('Inferred two-index descendant')
    return Scene.duplex(
        second_copy.segments,
        label='INFERRED — both selected well-index intervals and the copied insert',
    )


def index_contacts(filled, n_input, s_input):
    return StrandPCRGeometry(
        filled.state,
        (
            PCRStrandContact('left-tagged strand', n_input.id, n_input.state, len(S7)),
            PCRStrandContact('right-tagged strand', s_input.id, s_input.state, len(S5)),
        ),
        'INFERRED — standard ME-A/ME-B handle contacts after the initial polymerase hold. '
        'Table S4 supplies the eight-base windows. The complete ordered 5′ arms are unresolved.',
    )


def run_layout(run):
    return DepositedReadLayout(run, (('Read 1', 37), ('Read 2', 37)),
                               f'https://www.ncbi.nlm.nih.gov/sra/{run}')


def protocol_graph():
    graph = ProtocolGraph('DNTR-seq host DNA and mRNA library inputs', authority=SOURCE,
                          representation='published_instance')
    cell = graph.input('cell', 'One untreated HCT116 cell (VZA01702.A13) in its original well',
                       MaterialKind.BIOLOGICAL, primary=True)
    lysis = graph.input('lysis_buffer', 'Cell lysis buffer', MaterialKind.CONDITION)
    primer = graph.input('oligo_dt', 'Oligo-dT primer present in the initial lysis mix',
                         MaterialKind.OLIGO)
    ercc = graph.input('ercc', 'Independent ERCC RNA spike-in in the lysis mix',
                       MaterialKind.MOLECULAR)
    lysate = graph.product('lysed_cell', 'Cytosolic lysate and intact nucleus in one well',
                           MaterialKind.BIOLOGICAL)
    graph.react('lyse', 'Release cytosol while preserving the nucleus', StepKind.EXTRACTION,
                ((cell, InputRole.TEMPLATE), (lysis, InputRole.CONDITION),
                 (primer, InputRole.STRUCTURAL), (ercc, InputRole.STRUCTURAL)),
                (lysate,), source=SOURCE)

    transfer = graph.input('transfer', 'Centrifugation and aspiration above the well bottom',
                           MaterialKind.CONDITION)
    cytosol = graph.product('cytosol', 'Cytosolic aliquot in the receiving well plate',
                            MaterialKind.MOLECULAR)
    nucleus = graph.product('nuclear_fraction', 'Retained nucleus and residual material in the original well',
                            MaterialKind.BIOLOGICAL)
    graph.react('fractionate', 'Transfer cytosolic lysate; retain the nucleus in the original well',
                StepKind.SPLIT, ((lysate, InputRole.TEMPLATE), (transfer, InputRole.CONDITION)),
                (cytosol, nucleus), changes_molecule=False, source=SOURCE)

    proteinase = graph.input('proteinase_k', 'Proteinase K for nuclear lysis',
                             MaterialKind.CATALYST)
    released_dna = graph.product('released_dna', 'Accessible genomic DNA with proteolysis products',
                                 MaterialKind.MOLECULAR)
    graph.react('release_dna', 'Release genomic DNA from the retained nuclear fraction',
                StepKind.DEPROTEINIZATION,
                ((nucleus, InputRole.TEMPLATE), (proteinase, InputRole.CATALYST)),
                (released_dna,), source=SOURCE)
    heat = graph.input('proteinase_heat', 'Reported Proteinase K heat inactivation',
                       MaterialKind.CONDITION)
    accessible = graph.product('accessible_dna', 'Genomic DNA retained after protease inactivation',
                               MaterialKind.MOLECULAR)
    graph.react('inactivate_proteinase', 'Heat-inactivate Proteinase K in the same well',
                StepKind.THERMAL_TREATMENT,
                ((released_dna, InputRole.TEMPLATE), (heat, InputRole.CONDITION)),
                (accessible,), source=SOURCE)
    loaded = graph.input('loaded_tn5', 'Preloaded Tn5 stock with the published mosaic-end oligos',
                         MaterialKind.MOLECULAR)
    transposase = graph.product('tn5_catalyst', 'Transposase component of the loaded stock',
                                MaterialKind.CATALYST)
    adapters = graph.product('loaded_adapters', 'Published ME-A/ME-B and ME-Rev oligos',
                             MaterialKind.ADAPTER, state=adapter_loading_view(),
                             source=SOURCE + ', Key Resources Table p. e2')
    graph.react('identify_loaded_components', 'Identify the co-present components of the loaded Tn5',
                StepKind.GENERIC, ((loaded, InputRole.TEMPLATE),), (transposase, adapters),
                source=SOURCE, changes_molecule=False)
    buffer = graph.input('tagmentation_buffer', 'Reported nuclear tagmentation buffer',
                         MaterialKind.CONDITION)
    product = graph.product('tagged_dna', 'Selected tagmented genomic DNA with adapter arms',
                            MaterialKind.MOLECULAR, state=tagmentation_view(), inferred=True)
    graph.react('tagment', 'INFERRED — attach the mosaic-end adapters while fragmenting genomic DNA',
                StepKind.TAGMENTATION,
                ((accessible, InputRole.TEMPLATE), (adapters, InputRole.STRUCTURAL),
                 (transposase, InputRole.CATALYST),
                 (buffer, InputRole.CONDITION)), (product,), source=SOURCE)
    quench = graph.input('tn5_quench', 'Reported SDS inactivation treatment', MaterialKind.CONDITION)
    quenched = graph.product('quenched_genomic_input', 'Tagmented genomic preparation for same-well PCR',
                             MaterialKind.MOLECULAR, state=product.state, inferred=True)
    graph.react('quench_tn5', 'Inactivate Tn5 with SDS before same-well barcoding',
                StepKind.QUENCHING, ((product, InputRole.TEMPLATE), (quench, InputRole.CONDITION)),
                (quenched,), source=SOURCE, changes_molecule=False)
    graph.declare_reviewed_scope(
        ('cell', 'lysis_buffer', 'oligo_dt', 'ercc', 'lyse', 'transfer', 'fractionate'),
        SOURCE + ', DNTR-seq nuclear separation, p. e2; freeze/thaw, retained nucleus and cytosolic transfer.')
    graph.declare_reviewed_scope(
        ('proteinase_k', 'release_dna', 'proteinase_heat', 'inactivate_proteinase',
         'loaded_tn5', 'identify_loaded_components', 'tagmentation_buffer', 'tagment',
         'tn5_quench', 'quench_tn5'),
        SOURCE + ', DNTR-seq whole genome sequencing, p. e2; proteinase treatment, '
        'preloaded Tn5, buffer and SDS inactivation. Key Resources Table supplies the adapter orders.')
    rna_source = SOURCE + ', DNTR-seq mRNA libraries, selected HCT116 control from the screen'
    annealing = graph.input('mrna_primer_heat', '72 °C for 3 minutes', MaterialKind.CONDITION,
                            source=rna_source)
    rna_stock = graph.product('mrna_annealing_template', 'Cytosolic RNA in the transferred lysate',
                              MaterialKind.MOLECULAR)
    carried_primer = graph.product('mrna_carried_primer', 'Oligo(dT) already in the transferred lysate',
                                   MaterialKind.OLIGO)
    graph.react('identify_cytosolic_components', 'Identify RNA and carried oligo(dT) in the same lysate',
                StepKind.GENERIC, ((cytosol,InputRole.TEMPLATE),), (rna_stock,carried_primer),
                source=rna_source, changes_molecule=False)
    primed = graph.product('mrna_primed', 'Cytosolic RNA mixed with its preloaded oligo(dT)',
                           MaterialKind.MOLECULAR)
    graph.react('anneal_mrna_primer', 'Anneal the oligo(dT) already present in the cytosolic transfer',
                StepKind.HYBRIDIZATION, ((rna_stock,InputRole.TEMPLATE),(carried_primer,InputRole.STRUCTURAL),
                                         (annealing,InputRole.CONDITION)),
                (primed,), source=rna_source)
    tso_view = Scene()
    tso_view.strand('TSO', [
        Segment('TSO DNA body','AAGCAGTGGTATCAACGCAGAGTACAT'),
        Segment('Two riboguanosines','GG',note='Source rGrG'),
        Segment('Terminal LNA guanosine','G',note='Source +G'),
    ])
    tso = graph.input('mrna_tso', 'Published rGrG+G template-switch oligo',
                      MaterialKind.OLIGO, state=tso_view,
                      chemical_state={'source_ordering':'AAGCAGTGGTATCAACGCAGAGTACATrGrG+G'},
                      source=SOURCE + ', Key Resources Table p. e2')
    ss = graph.input('mrna_rt', 'Maxima H Minus reverse transcriptase used for the screen',
                     MaterialKind.CATALYST, source=rna_source)
    cdna = graph.product('mrna_rt_product', 'Cytosolic cDNA mixture before preamplification',
                         MaterialKind.MOLECULAR)
    graph.react('synthesize_mrna_cdna', 'Reverse-transcribe at 42 °C for 90 minutes with the source template-switch oligo',
                StepKind.REVERSE_TRANSCRIPTION, ((primed,InputRole.TEMPLATE),(ss,InputRole.CATALYST),
                                                (tso,InputRole.STRUCTURAL)),
                (cdna,), source=rna_source)
    heat_stop = graph.input('mrna_heat_stop', '70 °C for 5 minutes', MaterialKind.CONDITION,
                            source=rna_source)
    stopped = graph.product('mrna_stopped_cdna', 'Heat-treated cDNA preparation',
                            MaterialKind.MOLECULAR)
    graph.react('heat_stop_mrna_cdna', 'Heat-treat the reverse-transcription mixture',
                StepKind.THERMAL_TREATMENT, ((cdna,InputRole.TEMPLATE),(heat_stop,InputRole.CONDITION)),
                (stopped,), source=rna_source)
    preamp_source = rna_source + '; author protocols.io V.2, Oligonucleotides, cross-checks IS_PCR order'
    primer_view = Scene()
    primer_view.strand('IS_PCR', [Segment('Published IS_PCR', 'AAGCAGTGGTATCAACGCAGAGT')])
    mix = graph.input('mrna_preamp_mix', 'KAPA HiFi HotStart ReadyMix, IS_PCR primer and lambda exonuclease',
                      MaterialKind.MOLECULAR, source=rna_source)
    primer = graph.product('mrna_is_pcr', 'IS_PCR primer species from the preamplification mix',
                           MaterialKind.OLIGO, state=primer_view, source=preamp_source)
    polymerase = graph.product('mrna_preamp_pol', 'KAPA polymerase from the preamplification mix',
                               MaterialKind.CATALYST)
    dntps = graph.product('mrna_preamp_nt', 'Nucleotides from the same ReadyMix', MaterialKind.MOLECULAR)
    exonuclease = graph.product('mrna_preamp_exo', 'Lambda exonuclease from the same reaction mix',
                                MaterialKind.CATALYST)
    graph.react('identify_preamp_components', 'Identify the constituents of the preamplification mix',
                StepKind.GENERIC, ((mix, InputRole.TEMPLATE),), (polymerase, dntps, exonuclease, primer),
                changes_molecule=False, source=preamp_source)
    precursor = Scene()
    precursor.strand('cDNA', [Segment('Cytosolic cDNA', '[cDNA; terminal order unassigned]', placeholder=True)],
                     label='Cytosolic cDNA after the lambda exonuclease hold')
    incubated = graph.product('mrna_exo_product', 'cDNA preparation after the lambda exonuclease hold',
                              MaterialKind.MOLECULAR, state=precursor)
    held_polymerase = graph.product('mrna_held_preamp_pol', 'Co-present KAPA polymerase', polymerase.kind)
    held_dntps = graph.product('mrna_held_preamp_nt', 'Co-present nucleotides', dntps.kind)
    held_primer = graph.product('mrna_held_is_pcr', 'Co-present IS_PCR primer', primer.kind,
                                state=primer.state)
    graph.react('mrna_exonuclease_hold', 'Hold the preamplification mixture with lambda exonuclease',
                StepKind.DIGESTION, ((stopped, InputRole.TEMPLATE), (exonuclease, InputRole.CATALYST),
                                      (polymerase, InputRole.CATALYST), (dntps, InputRole.STRUCTURAL),
                                      (primer, InputRole.STRUCTURAL)),
                (incubated, held_polymerase, held_dntps, held_primer), source=preamp_source)
    incorporated = primer_view.strands['IS_PCR'].segs[0]
    transcript_core = Segment('Cytosolic cDNA interior', 'X' * 24, placeholder=True,
                              inferred=True)
    amplified_mrna = Scene()
    amplified_mrna.strand('cDNA daughter', (incorporated, transcript_core),
                          label='Selected cDNA daughter carrying the IS_PCR interval')
    opposite, = complement_segments((transcript_core,))
    amplified_mrna.anneal('paired cDNA interior', (opposite,), to='cDNA daughter',
                         pair=(opposite.name, transcript_core.name))
    amplified_mrna.note('cDNA daughter', 'The primer-derived region is shown on a productive copy. '
                        'The opposite end and initial contact are unassigned.')
    preamplified = graph.product('mrna_preamplified', 'Preamplified cDNA for bead cleanup',
                                 MaterialKind.MOLECULAR, state=amplified_mrna, inferred=True)
    graph.react('mrna_preamplification', 'Preamplify cDNA using 21 cycles and one IS_PCR species',
                StepKind.PCR, ((incubated, InputRole.TEMPLATE), (held_primer, InputRole.STRUCTURAL),
                               (held_polymerase, InputRole.CATALYST), (held_dntps, InputRole.STRUCTURAL)),
                (preamplified,), geometry=PCRGeometry.unavailable(
                    incubated.state, symmetric_species=True, reason='The selected native cDNA terminal '
                    'products and occupied primer sites after exonuclease treatment remain open.'),
                source=rna_source)
    stock = preamplified
    for pass_number in (1, 2):
        beads = graph.input(f'mrna_preamp_beads_{pass_number}', '0.7× SPRI beads',
                            MaterialKind.SELECTION, source=rna_source)
        recovered = graph.product(f'mrna_preamp_clean_{pass_number}', 'Recovered preamplified cDNA',
                                  MaterialKind.MOLECULAR, state=stock.state)
        removed = graph.product(f'mrna_preamp_waste_{pass_number}', 'Excluded SPRI fractions',
                                MaterialKind.WASTE)
        graph.react(f'mrna_preamp_cleanup_{pass_number}', f'Recover preamplified cDNA, SPRI pass {pass_number}',
                    StepKind.CLEANUP, ((stock, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                    (recovered, removed), source=rna_source)
        graph.discard(removed, 'Physical cleanup rejects.')
        stock = recovered
    aliquot = graph.product('mrna_qc_aliquot', 'Analytical cDNA aliquot from an example sampled well',
                            MaterialKind.QC, state=stock.state, inferred=True)
    retained = graph.product('mrna_retained_cdna', 'Cleaned cDNA retained for library construction',
                             MaterialKind.MOLECULAR, state=stock.state, inferred=True)
    graph.react('mrna_qc_split', 'INFERRED — allocate cDNA from a sampled well for quantification',
                StepKind.SPLIT, ((stock, InputRole.TEMPLATE),), (aliquot, retained),
                changes_molecule=False, source=QUANT_SOURCE)
    dye = graph.input('mrna_qc_dye', 'Qubit HS dsDNA reagent and plate reader',
                      MaterialKind.CONDITION, source=QUANT_SOURCE)
    measured = graph.product('mrna_qc_result', 'Assayed material from the sampled well',
                             MaterialKind.QC, inferred=True)
    sample_result = graph.product('mrna_sample_concentration', 'Concentration estimate for the sampled well',
                                  MaterialKind.CONDITION, inferred=True)
    graph.react('mrna_measure_cdna', 'INFERRED — quantify the analytical cDNA aliquot',
                StepKind.GENERIC, ((aliquot, InputRole.TEMPLATE), (dye, InputRole.CONDITION)),
                (measured, sample_result), changes_molecule=False, source=QUANT_SOURCE)
    graph.mark_terminal(Terminal(measured.id, Disposition.QC,
                               'Version 1 samples selected wells for a plate-wide estimate.'))
    peers = graph.input('mrna_other_well_estimates', 'Concentration estimates from the other sampled wells',
                        MaterialKind.CONDITION, source=QUANT_SOURCE)
    average = graph.product('mrna_plate_estimate', 'Average cDNA concentration across sampled wells',
                            MaterialKind.CONDITION, inferred=True)
    graph.react('mrna_estimate_plate', 'Average the sampled-well concentration estimates',
                StepKind.GENERIC, ((sample_result, InputRole.CONDITION), (peers, InputRole.CONDITION)),
                (average,), changes_molecule=False, source=QUANT_SOURCE)
    target = graph.input('mrna_normalization_target', 'Nominal target of 150 pg/µL in 15 µL',
                         MaterialKind.CONDITION, source=QUANT_SOURCE)
    normalized = graph.product('mrna_normalized_cdna', 'Normalized cDNA on the library-input dilution plate',
                               MaterialKind.MOLECULAR, state=retained.state, inferred=True,
                               source=QUANT_SOURCE)
    graph.react('mrna_normalize_cdna', 'Use the sampled-well average to prepare the cDNA dilution plate',
                StepKind.GENERIC, ((retained, InputRole.TEMPLATE), (average, InputRole.CONDITION),
                                   (target, InputRole.CONDITION)), (normalized,),
                changes_molecule=False, source=QUANT_SOURCE)
    finishing_source = SOURCE + ', DNTR-seq single-cell mRNA libraries (p. e3)'
    plate_transfer = graph.input('mrna_tagmentation_allocation', '0.7 µL from the cDNA dilution plate',
                                 MaterialKind.CONDITION, source=finishing_source)
    tagmentation_input = graph.product('mrna_for_tagmentation', 'Chosen diluted cDNA aliquot',
                                      MaterialKind.MOLECULAR, state=normalized.state)
    reserve = graph.product('mrna_dilution_reserve', 'Remaining dilution-plate cDNA stock',
                           MaterialKind.MOLECULAR, state=normalized.state)
    graph.react('mrna_split_diluted_cdna', 'Take the source aliquot into tagmentation',
                StepKind.SPLIT, ((normalized, InputRole.TEMPLATE), (plate_transfer, InputRole.CONDITION)),
                (tagmentation_input, reserve), changes_molecule=False, source=finishing_source)
    graph.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED,
                                 'The source does not assign a downstream use to the remainder.'))
    tn5 = graph.input('mrna_tagmentation_enzyme', 'Tn5 for the separate cDNA tagmentation reaction',
                      MaterialKind.CATALYST, source=finishing_source)
    adaptor = graph.input('mrna_tagmentation_adaptor', 'ME-A/ME-B adapter species as above in Methods',
                          MaterialKind.ADAPTER, state=adapters.state, source=finishing_source)
    buffer = graph.input('mrna_tagmentation_conditions', 'Source tagmentation buffer and incubation',
                         MaterialKind.CONDITION, source=finishing_source)
    tagged_view = tagmentation_view('cDNA')
    tagged = graph.product('mrna_tagmented', 'Tagged cDNA in the tagmentation plate',
                           MaterialKind.MOLECULAR, state=tagged_view, inferred=True)
    graph.react('mrna_tagment_cdna', 'Tagment the diluted cDNA', StepKind.TAGMENTATION,
                ((tagmentation_input, InputRole.TEMPLATE), (adaptor, InputRole.STRUCTURAL),
                 (tn5, InputRole.CATALYST), (buffer, InputRole.CONDITION)), (tagged,),
                source=finishing_source)
    sds = graph.input('mrna_tagmentation_quencher', 'SDS added immediately after tagmentation',
                      MaterialKind.CONDITION, source=finishing_source)
    quenched_cdna = graph.product('mrna_quenched', 'Quenched tagmented cDNA in the same plate',
                                  MaterialKind.MOLECULAR, state=tagged.state)
    graph.react('mrna_quench_tn5', 'Quench cDNA tagmentation before same-plate indexing PCR',
                StepKind.QUENCHING, ((tagged, InputRole.TEMPLATE), (sds, InputRole.CONDITION)),
                (quenched_cdna,), changes_molecule=False, source=finishing_source)
    graph.declare_reviewed_scope((plate_transfer.id, 'mrna_split_diluted_cdna', tn5.id, adaptor.id,
                                  buffer.id, 'mrna_tagment_cdna', sds.id, 'mrna_quench_tn5'),
                                 finishing_source)
    graph.declare_reviewed_scope(('mrna_qc_split', dye.id, 'mrna_measure_cdna', peers.id,
                                  'mrna_estimate_plate', target.id, 'mrna_normalize_cdna',
                                  normalized.id), QUANT_SOURCE)
    graph.declare_reviewed_scope((
        annealing.id, 'identify_cytosolic_components', 'anneal_mrna_primer', tso.id, ss.id,
        'synthesize_mrna_cdna', heat_stop.id, 'heat_stop_mrna_cdna', mix.id,
        'identify_preamp_components', 'mrna_exonuclease_hold', 'mrna_preamplification',
        'mrna_preamp_beads_1', 'mrna_preamp_cleanup_1', 'mrna_preamp_beads_2',
        'mrna_preamp_cleanup_2',
    ), preamp_source)
    dna_source = SOURCE + ', DNTR-seq single-cell DNA libraries'
    n_primer, s_primer = index_primers()
    first_index = graph.input('nuclear_index_primer_a', 'Inferred N213 well-index primer interval',
                              MaterialKind.OLIGO, state=n_primer, source=INDEX_SOURCE, inferred=True)
    second_index = graph.input('nuclear_index_primer_b', 'Inferred S317 well-index primer interval',
                               MaterialKind.OLIGO, state=s_primer, source=INDEX_SOURCE, inferred=True)
    pcr_mix = graph.input('nuclear_pcr_mix', 'Published nuclear-library PCR mixture',
                          MaterialKind.CATALYST, source=dna_source)
    program = graph.input('nuclear_pcr_program',
                          'Published polymerase hold followed by 18 indexing cycles',
                          MaterialKind.CONDITION, source=dna_source)
    filled = graph.product('filled_nuclear_template', 'Representative gap-filled genomic template',
                           MaterialKind.MOLECULAR, state=filled_tag_view(quenched.state), inferred=True)
    graph.react('nuclear_fill', 'INFERRED — fill the target staggers during the initial polymerase hold',
                StepKind.EXTENSION, ((quenched, InputRole.TEMPLATE), (pcr_mix, InputRole.CATALYST),
                                     (program, InputRole.CONDITION)), (filled,), source=dna_source)
    dna_geometry = index_contacts(filled, first_index, second_index)
    indexed = graph.product('indexed_nuclear_well', 'Amplified genomic DNA in the original well',
                            MaterialKind.MOLECULAR,
                            state=indexed_view(dna_geometry), inferred=True)
    graph.react('nuclear_pcr', 'Amplify the quenched genomic preparation in the same well',
                StepKind.PCR, ((filled, InputRole.TEMPLATE), (pcr_mix, InputRole.CATALYST),
                               (first_index, InputRole.STRUCTURAL),
                               (second_index, InputRole.STRUCTURAL),
                               (program, InputRole.CONDITION)), (indexed,),
                geometry=dna_geometry,
                source=dna_source)
    aliquot = graph.product('nuclear_pool_aliquot', 'Selected well contribution to the nuclear pool',
                            MaterialKind.MOLECULAR, state=indexed.state)
    reserve = graph.product('nuclear_well_reserve', 'Untransferred amplified well material',
                            MaterialKind.MOLECULAR, state=indexed.state)
    graph.react('allocate_nuclear_pool', 'Withdraw the reported 1.5 µL from the indexed well',
                StepKind.SPLIT, ((indexed, InputRole.TEMPLATE),), (aliquot, reserve),
                changes_molecule=False, source=dna_source)
    graph.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED, 'The paper does not assign a downstream fate.'))
    other_wells = graph.input('other_nuclear_wells', 'Contributions from other amplified wells',
                              MaterialKind.MOLECULAR, primary=True, source=dna_source)
    pooled_view = deepcopy(indexed.state)
    pooled_view.blank('top')
    pooled_view.strand('other wells', [Segment('Unassigned other well contributions',
                       '[other indexed nuclear libraries]', placeholder=True)])
    pooled = graph.product('nuclear_pool', 'Combined indexed nuclear library stock',
                           MaterialKind.MOLECULAR, state=pooled_view)
    graph.react('pool_nuclear_wells', 'Combine the selected well contributions',
                StepKind.POOL, ((aliquot, InputRole.TEMPLATE), (other_wells, InputRole.TEMPLATE)),
                (pooled,), source=dna_source)
    stock = pooled
    for pass_number in (1, 2):
        cleanup = graph.input(f'nuclear_beads_{pass_number}', '0.9× SPRI cleanup',
                              MaterialKind.SELECTION, source=dna_source)
        recovered = graph.product(f'nuclear_clean_{pass_number}', 'Recovered nuclear library pool',
                                  MaterialKind.MOLECULAR, state=stock.state)
        removed = graph.product(f'nuclear_waste_{pass_number}', 'Separated SPRI fractions',
                                MaterialKind.WASTE)
        graph.react(f'nuclear_cleanup_{pass_number}', f'Recover the pooled library, SPRI pass {pass_number}',
                    StepKind.CLEANUP, ((stock, InputRole.TEMPLATE), (cleanup, InputRole.SELECTION)),
                    (recovered, removed), changes_molecule=False, source=dna_source)
        graph.discard(removed, 'Separated physical cleanup fractions.')
        stock = recovered
    instrument = graph.input('nuclear_sequencer', 'Deposited NextSeq 500 for the selected nuclear library',
                             MaterialKind.CONDITION, source=ARCHIVE_SOURCE)
    loaded = graph.product('nuclear_library_loaded', 'Recovered nuclear pool submitted to sequencing',
                           MaterialKind.LIBRARY, state=stock.state)
    graph.react('submit_nuclear_pool', 'Submit the recovered nuclear pool for sequencing',
                StepKind.GENERIC, ((stock, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=ARCHIVE_SOURCE)
    graph.sequence(loaded, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        read_uses={'Read 1': 'Map the pair to define an individual genomic fragment',
                   'Read 2': 'Map the pair to define an individual genomic fragment'},
        deposited_reads=(run_layout(DNA_RUN),),
        limitation='The matched nuclear deposit contains two fixed 37-base reads and identifies '
                   'NextSeq 500. The article names NextSeq 550. The original run mask and index '
                   'acquisition remain unresolved.',
    ))
    graph.declare_reviewed_scope((
        first_index.id, second_index.id, pcr_mix.id, 'nuclear_fill', 'nuclear_pcr', 'allocate_nuclear_pool',
        other_wells.id, 'pool_nuclear_wells', 'nuclear_beads_1', 'nuclear_cleanup_1',
        'nuclear_beads_2', 'nuclear_cleanup_2',
    ), dna_source)
    graph.declare_reviewed_scope((instrument.id, 'submit_nuclear_pool', loaded.id), ARCHIVE_SOURCE)
    graph.declare_reviewed_scope((program.id,), dna_source)
    rna_finish = SOURCE + ', DNTR-seq mRNA libraries, p. e3, barcoding and recovery'
    rna_primer_a = graph.input('mrna_index_primer_a', 'Inferred N213 well-index primer interval',
                               MaterialKind.OLIGO, state=n_primer, source=INDEX_SOURCE, inferred=True)
    rna_primer_b = graph.input('mrna_index_primer_b', 'Inferred S317 well-index primer interval',
                               MaterialKind.OLIGO, state=s_primer, source=INDEX_SOURCE, inferred=True)
    rna_polymerase = graph.input('mrna_index_polymerase', 'Source KAPA HiFi DNA Polymerase',
                                 MaterialKind.CATALYST, source=rna_finish)
    rna_pcr_supply = graph.input('mrna_index_supplies', 'Source dNTP contribution',
                                 MaterialKind.MOLECULAR, source=rna_finish)
    rna_pcr_program = graph.input('mrna_index_program', 'Source PCR master mix, water and 12-cycle program',
                                  MaterialKind.CONDITION, source=rna_finish)
    rna_filled = graph.product('filled_mrna_template', 'Representative gap-filled cDNA fragment',
                               MaterialKind.MOLECULAR, state=filled_tag_view(quenched_cdna.state), inferred=True)
    graph.react('mrna_fill', 'INFERRED — fill the cDNA target staggers during the initial hold',
                StepKind.EXTENSION, ((quenched_cdna, InputRole.TEMPLATE),
                                     (rna_polymerase, InputRole.CATALYST),
                                     (rna_pcr_supply, InputRole.NUCLEOTIDES),
                                     (rna_pcr_program, InputRole.CONDITION)), (rna_filled,), source=rna_finish)
    rna_geometry = index_contacts(rna_filled, rna_primer_a, rna_primer_b)
    rna_indexed = graph.product('mrna_indexed_well', 'Indexed cDNA at the original cDNA well address',
                               MaterialKind.MOLECULAR,
                               state=indexed_view(rna_geometry), inferred=True)
    graph.react('mrna_index_pcr', 'Amplify and index the quenched cDNA in the same plate',
                StepKind.PCR, ((rna_filled, InputRole.TEMPLATE),
                               (rna_primer_a, InputRole.STRUCTURAL),
                               (rna_primer_b, InputRole.STRUCTURAL),
                               (rna_polymerase, InputRole.CATALYST),
                               (rna_pcr_supply, InputRole.NUCLEOTIDES),
                               (rna_pcr_program, InputRole.CONDITION)), (rna_indexed,),
                geometry=rna_geometry, source=rna_finish)
    rna_contribution = graph.product('mrna_pool_aliquot', 'Selected indexed cDNA contribution',
                                     MaterialKind.MOLECULAR, state=rna_indexed.state)
    rna_reserve = graph.product('mrna_well_reserve', 'Untransferred indexed cDNA',
                                MaterialKind.MOLECULAR, state=rna_indexed.state)
    graph.react('mrna_allocate_pool', 'Withdraw the reported 2.5 µL from the indexed cDNA well',
                StepKind.SPLIT, ((rna_indexed, InputRole.TEMPLATE),),
                (rna_contribution, rna_reserve), changes_molecule=False, source=rna_finish)
    graph.mark_terminal(Terminal(rna_reserve.id, Disposition.UNRESOLVED,
                                 'The paper does not assign a downstream fate.'))
    other_rna = graph.input('other_mrna_wells', 'Contributions from other indexed cDNA wells',
                             MaterialKind.MOLECULAR, primary=True, source=rna_finish)
    rna_pooled_view = deepcopy(rna_indexed.state)
    rna_pooled_view.blank('top')
    rna_pooled_view.strand('other wells', [Segment('Unassigned other well contributions',
                           '[other indexed cDNA libraries]', placeholder=True)])
    rna_stock = graph.product('mrna_well_pool', 'Combined indexed cDNA well contributions',
                              MaterialKind.MOLECULAR, state=rna_pooled_view)
    graph.react('pool_mrna_wells', 'Combine separately indexed cDNA well contributions',
                StepKind.POOL, ((rna_contribution, InputRole.TEMPLATE), (other_rna, InputRole.TEMPLATE)),
                (rna_stock,), source=rna_finish)
    for pass_number in (1, 2):
        beads = graph.input(f'mrna_final_beads_{pass_number}', '0.9× SPRI cleanup',
                            MaterialKind.SELECTION, source=rna_finish)
        recovered = graph.product(f'mrna_final_clean_{pass_number}', 'Recovered cDNA library pool',
                                  MaterialKind.MOLECULAR, state=rna_stock.state)
        waste = graph.product(f'mrna_final_waste_{pass_number}', 'Separated SPRI fractions',
                              MaterialKind.WASTE)
        graph.react(f'mrna_final_cleanup_{pass_number}', f'Recover the cDNA pool, SPRI pass {pass_number}',
                    StepKind.CLEANUP, ((rna_stock, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                    (recovered, waste), changes_molecule=False, source=rna_finish)
        graph.discard(waste, 'Separated physical cleanup fractions.')
        rna_stock = recovered
    rna_sequencer = graph.input('mrna_sequencer', 'Deposited NextSeq 500 for the selected cDNA library',
                               MaterialKind.CONDITION, source=ARCHIVE_SOURCE)
    rna_loaded = graph.product('mrna_library_loaded', 'Recovered cDNA pool submitted to sequencing',
                               MaterialKind.LIBRARY, state=rna_stock.state)
    graph.react('submit_mrna_pool', 'Submit the recovered cDNA pool for sequencing',
                StepKind.GENERIC, ((rna_stock, InputRole.TEMPLATE), (rna_sequencer, InputRole.CONDITION)),
                (rna_loaded,), changes_molecule=False, source=ARCHIVE_SOURCE)
    graph.sequence(rna_loaded, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        deposited_reads=(run_layout(RNA_RUN),),
        limitation='The matched cDNA deposit contains two fixed 37-base reads and identifies '
                   'NextSeq 500. The article names NextSeq 550 and summarizes aligned reads by gene. '
                   'The original run mask and index acquisition remain unresolved.',
    ))
    graph.declare_reviewed_scope((
        rna_primer_a.id, rna_primer_b.id, rna_polymerase.id, rna_pcr_supply.id,
        rna_pcr_program.id, 'mrna_fill', 'mrna_index_pcr',
        'mrna_allocate_pool', other_rna.id, 'pool_mrna_wells', 'mrna_final_beads_1',
        'mrna_final_cleanup_1', 'mrna_final_beads_2', 'mrna_final_cleanup_2',
    ), rna_finish)
    graph.declare_reviewed_scope((rna_sequencer.id, 'submit_mrna_pool', rna_loaded.id), ARCHIVE_SOURCE)
    graph.add_source_item(SourceItem(
        'selected_indexing_geometry', 'Native DNTR indexed-primer orders and sequencing contacts',
        'Published Table S4 and the matching file ordinals support the plate-2 A13 index '
        'intervals. The named standard Tn5 adapters support inferred PCR contacts. '
        'The complete custom oligo orders and native sequencing-primer landing remain open.'))
    graph.add_source_item(SourceItem(
        'selected_nuclear_acquisition', 'Selected native nuclear-library sequencing configuration',
        'The matched archive verifies both deposited mate lengths for the selected nuclear '
        'and cDNA libraries. The acquisition mask and index streams remain open.'))
    graph.cover_source_item(SourceCoverage(
        'selected_nuclear_acquisition', 'modelled', 'submit_nuclear_pool',
        'This sampled library has matched deposited read lengths. The physical run mask and '
        'technical index acquisition remain explicitly outside that evidence.'))
    return graph


def render_page():
    from page import head, info
    from protocol_views import deposited_read_layouts, sequencing_limitation
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    dna_plan = graph.sequencing['nuclear_library_loaded']
    rna_plan = graph.sequencing['mrna_library_loaded']
    return '\n'.join((
        head('DNTR-seq'), '<main class="wrap"><h1>DNTR-seq</h1>',
        f'<p><a href="{PAPER}">Published Key Resources and Methods</a> · '
        '<a href="01_dntr_seq.html">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        '<p>The matched untreated HCT116 cell has paired 37-base deposits for both '
        'libraries. The nuclear mates define genomic fragments for coverage and copy number. '
        'The cDNA mates provide transcript-derived sequence for counts by gene. '
        'The two well-index intervals link the independently prepared libraries to the same cell.</p>',
        info('The matched records name NextSeq 500. The article Methods name NextSeq 550. '
             'The selected technical index acquisition and full custom primer orders remain open.'),
        panel(graph.materials['indexed_nuclear_well'].state.rows(),
              caption='INFERRED — selected nuclear library intervals before pooling'),
        read_spec_table((
            read_spec('Read 1', 37, 'First genomic mate or cDNA mate in its own library.', 'include'),
            read_spec('Read 2', 37, 'Opposite genomic mate or cDNA mate in its own library.', 'include'),
        ), 'Fixed lengths of the deposited mates. The physical run mask is unresolved.'),
        '<h2>Nuclear library preparation</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, 'indexed_nuclear_well',
                                                    stop_steps={'inactivate_proteinase'})),
        '<details><summary>Full nuclear preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'nuclear_library_loaded')),
        '</details>',
        '<details><summary>Separate cytosolic cDNA library</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'mrna_library_loaded')), '</details>',
        '<details><summary>Matched DNA and RNA runs and Table S4 well indexes</summary>',
        deposited_read_layouts(dna_plan, 'nuclear DNA'),
        deposited_read_layouts(rna_plan, 'cytosolic cDNA'),
        sequencing_limitation(dna_plan, 'nuclear DNA'),
        sequencing_limitation(rna_plan, 'cytosolic cDNA'),
        info(f'The author DNA/RNA filenames associate well A13 with sample ordinal S577. '
             f'The corresponding plate-2 row of <a href="{TABLE_S4}">published Table S4</a> '
             'gives N213 and S317. The modeled index intervals use that inference.'),
        '</details>',
        '<details><summary>cDNA normalization and vendor reference</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'mrna_plate_estimate',
                                                    stop_steps={'mrna_qc_split'}), reference=True),
        info(f'<a href="{DETAILED_V1}">Cited DNTR-seq Version 1</a> measures selected wells by '
             'Qubit HS dsDNA before normalizing the cDNA for tagmentation.'),
        info('The cited March 2020 Version 1 protocol reports an example pooled nuclear DNA '
             'library sequenced on NextSeq with 37-base paired reads and two 8-base indexes '
             '(step 11). The published article names NextSeq 550. Assignment of the example '
             'mask to the selected article library remains open.'),
        panel(graph.materials['loaded_adapters'].state.rows(),
              caption='Published ME-A and ME-B paired to the phosphorylated ME-Rev'),
        '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check

    graph = protocol_graph()
    checks = Check()
    checks('Both fractions derive from the same pre-transfer well',
           graph.steps['fractionate'].outputs, ('cytosol', 'nuclear_fraction'))
    checks('DNA preparation uses the retained nucleus',
           graph.steps['release_dna'].inputs[0].material, 'nuclear_fraction')
    checks('The transferred cytosol stays separate from nuclear proteolysis',
           graph._consumers['cytosol'], ['identify_cytosolic_components'])
    checks('The cDNA branch indexes its own tagmented fragments',
           (graph.steps['mrna_fill'].inputs[0].material, graph.steps['mrna_index_pcr'].inputs[0].material),
           ('mrna_quenched', 'filled_mrna_template'))
    checks('The submitted cDNA pool comes from the second post-index cleanup',
           graph.steps['submit_mrna_pool'].inputs[0].material, 'mrna_final_clean_2')
    checks('Both branches carry the selected Table S4 parts into their pool',
           tuple(tuple(part.feature.id for part in graph.materials[name].state.strands['top'].segs
                       if part.feature)
                 for name in ('nuclear_library_loaded', 'mrna_library_loaded')),
           (('dntr.s317', 'dntr.n213'), ('dntr.s317', 'dntr.n213')))
    checks('Partial graph remains private', bool(graph.publication_problems()), True)
    checks.report()


if __name__ == '__main__':
    selftest()
