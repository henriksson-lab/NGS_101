"""Original2013 PRO-cap source-owned graph; later chemistry is comparator only."""
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, revcomp
import illumina as il
from pcr import PCRGeometry, PrimerExtension
from protocol_graph import DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind, Terminal
from protocol_model import molecule, role
import seqprimers as sp

TITLE = 'PRO-cap — original 2013 capped precision run-on sequencing'
NOTES = '01_pro_cap.html'
SOURCE = '<a href="https://doi.org/10.1126/science.1229386">Kwak et al., Science (2013)</a>; original author-hosted SOM contains both PRO-seq and PRO-cap.'
SUMMARY = ("The view starts with 3′-adapter-ligated RNA retained by its biotin label, "
           "installed during the earlier run-on of engaged polymerases. PRO-cap leaves "
           "the native capped 5′ end intact until AP/TAP treatment and 5′ adapter ligation.")
CAVEAT = ('The original 2013 branch omits fragmentation and PNK; Antarctic phosphatase precedes TAP. The later 2016 protocol adds an exonuclease branch and is not substituted here. '
          'The <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1032759">GSM1032759</a> Description identifies Small RNA Preparation v1.5. '
           'Its shared Extraction protocol lists base hydrolysis and its Data processing field lists reverse complementation. '
           'The PRO-cap-specific supplement omits fragmentation and maps reads without reverse complementation. The workflow follows the PRO-cap-specific instructions. '
           'The <a href="https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsSmallRNA.htm">'
           'Illumina sequence table</a> supplies the 5-prime adapter shared by v1.5 and TruSeq Small RNA. '
           'The 3-prime reagent, full RT/PCR oligos, index configuration and loaded run primers remain unassigned. '
           'INFERRED — the Small RNA v1.5 3-prime adapter is shown as a candidate, with its documented 5-prime rApp and 3-prime ddC. '
          'INFERRED — possible uncapped, biotin-labelled 5-prime-OH RNA is a logical outcome class, not a physically separated fraction. Its later fate is unresolved; streptavidin selects biotin rather than cap status.')
FINAL_LIBRARY = Construct((role('library end unresolved'),
                           role('nascent RNA-derived cDNA'),
                           role('opposite end and index unresolved')),
                          name='original 2013 PRO-cap role-level endpoint')
FINAL_CAPTION = 'Original 2013 library roles only. The complete historical adapter/primer architecture and index width are unassigned; later comparator oligos are not asserted as historical reagents.'
SEQ_PRIMERS = ()
SEQUENCING_ENDING = 'Original SOM maps PRO-cap reads in the sequenced orientation and calls initiation from the aligned 5′ coordinate. This coordinate is derived after mapping. GenomeAnalyzer 2/HiSeq 2000 are named; acquired cycles and loaded primers are unassigned.'
SEQUENCING_UNAVAILABLE = 'A complete original 2013 loaded sequencing-primer set and corresponding library geometry have not been declared in this model.'
READ_SPECS = (sp.read_spec("Read 1", "unassigned",
                         "Nascent-RNA sense 5′ boundary used to identify initiation", "include"),)
READ_SPECS_NOTE = ("The 2013 PRO-cap supplement maps reads in their sequenced orientation. "
                   "The shared GEO processing description instead lists reverse complementation. "
                   "The displayed readout follows the PRO-cap supplement.")

# Later2016 Table1 comparator declarations, deliberately not primary graph inputs.
RA3_2016 = il.TRUSEQ_SMALL_RNA_RA3.replace('T','U')
RA5_2016 = il.TRUSEQ_SMALL_RNA_RA5.replace('T','U')
RTP_2016 = 'G' + revcomp(il.TRUSEQ_SMALL_RNA_RA3)
RP1_2016 = il.P5 + il.TRUSEQ_SMALL_RNA_RA5[:21]
RPI_2016 = il.P7 + 'N'*6 + 'GTGACTGGAGTTCCTTGGCACCCGAGAATTCCA'

# Original SOM names the standard Illumina 5′ adapter. GEO GSM1032759
# identifies Small RNA Preparation v1.5, which shares this sequence with TruSeq.
ADAPTER_5_SOURCE = (
    '<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1032759">GSM1032759</a>, '
    'Description; Illumina <a href="https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsSmallRNA.htm">'
    'Small RNA v1 and v1.5 oligonucleotide sequences</a>.'
)
ADAPTER_5 = Segment('standard Illumina 5′ RNA adapter', il.TRUSEQ_SMALL_RNA_RA5.replace('T', 'U'), 'r1')
NAS_CAPPED = role('cap-origin nascent RNA')
NAS_UNCAPPED = role('uncapped nascent RNA', inferred=True)
ADAPTER_3_REGION = role('3′ RNA adapter; selected reagent unassigned')


def _three_prime_reference():
    """Local reference for the historically plausible Small RNA v1.5 stock."""
    fragment = role('eligible nascent RNA')
    # Illumina Small RNA v1.5 vendor table gives the same core as P7_RC.
    adapter = Segment('Small RNA v1.5 adapter body', il.P7_RC, inferred=True)
    ready = Scene()
    ready.strand('nascent RNA', (fragment,), mod3='OH')
    ready.strand('candidate adapter', (adapter,), mod5='rApp', mod3='ddC')
    ready.ligation_end('nascent RNA', fragment.name, kind='single-strand',
                       polarity='3-prime', owner='substrate', text='Eligible RNA 3′ hydroxyl')
    ready.ligation_end('candidate adapter', adapter.name, kind='single-strand',
                       polarity='5-prime', text='Candidate adapter 5′ rApp')
    joined = Scene()
    joined.strand('candidate ligated RNA', (fragment, adapter), mod3='ddC')
    joined.junction('candidate ligated RNA', fragment.name, adapter.name,
                    'sealed local 3′ adapter junction')
    return ready, joined


def _show_uncapped_class(scene):
    scene.strand('possible uncapped RNA', (NAS_UNCAPPED, ADAPTER_3_REGION), mod5='OH',
                 label='INFERRED — co-carried uncapped RNA')
    scene.junction('possible uncapped RNA', NAS_UNCAPPED.name, ADAPTER_3_REGION.name,
                   'retained 3′ adapter junction')


def _cap_selection_state(label, end):
    scene = Scene()
    scene.strand('cap-origin RNA', (NAS_CAPPED, ADAPTER_3_REGION), mod5=end, label=label)
    scene.junction('cap-origin RNA', NAS_CAPPED.name, ADAPTER_3_REGION.name,
                   'retained 3′ adapter junction')
    _show_uncapped_class(scene)
    return scene


def _cap_ligation_product():
    scene = Scene()
    scene.strand('ligated RNA', (ADAPTER_5, NAS_CAPPED, ADAPTER_3_REGION),
                 label='5′-adapter-ligated RNA')
    scene.junction('ligated RNA', ADAPTER_5.name, NAS_CAPPED.name,
                   'sealed 5′ adapter junction')
    scene.junction('ligated RNA', NAS_CAPPED.name, ADAPTER_3_REGION.name,
                   'retained 3′ adapter junction')
    _show_uncapped_class(scene)
    return scene


def _cap_ligation_geometry():
    scene = Scene()
    scene.strand('adapter', (ADAPTER_5,), mod3='OH')
    scene.strand('substrate', (NAS_CAPPED, ADAPTER_3_REGION), mod5='P')
    scene.ligation_end('adapter', ADAPTER_5.name, kind='single-strand',
                       polarity='3-prime', text='adapter 3′ hydroxyl')
    scene.ligation_end('substrate', NAS_CAPPED.name, kind='single-strand',
                       polarity='5-prime', owner='substrate',
                       text='decapped RNA 5′ monophosphate')
    return AdapterLigationGeometry.known(
        'single-strand', scene,
        statement='The standard Illumina 5′ adapter 3′ hydroxyl joins the monophosphate at the decapped RNA 5′ end.')


def _ligate_adapter(graph, end, template, state, adapter_label, ligase_label, geometry,
                    *, adapter_state=None, source=None):
    adapter = graph.input(end + '_adapter', adapter_label, MaterialKind.ADAPTER,
                          state=adapter_state, source=source)
    ligase = graph.input(end + '_ligase', ligase_label, MaterialKind.CATALYST)
    product = graph.product(end + '_product', end + '-adapter-ligated nascent RNA',
                            MaterialKind.MOLECULAR, state=state)
    graph.react(end + '_ligation', 'Ligate the ' + ('5′' if end == 'five_prime' else '3′') + ' RNA adapter',
                StepKind.LIGATION,
                ((template, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (product,), geometry=geometry)
    return product


def protocol_graph():
    source = SOURCE
    final = FINAL_LIBRARY
    graph = ProtocolGraph(TITLE, authority=source)
    nuclei = graph.input('nuclei', 'isolated nuclei containing engaged RNA polymerases', MaterialKind.BIOLOGICAL, state=molecule('isolated nuclei', (role('engaged RNA polymerase'), role('nascent RNA'))), primary=True)
    label_name = 'four biotin-NTPs'
    label = graph.input('labelled_ntp', label_name + ' run-on substrates', MaterialKind.MOLECULAR)
    polymerase = graph.input('engaged_polymerase', 'engaged endogenous RNA polymerase', MaterialKind.CATALYST)
    runon = graph.product('runon_rna', 'affinity-labelled nuclear run-on RNA', MaterialKind.MOLECULAR, state=molecule('labelled run-on RNA', (role('capped or uncapped nascent 5-prime end'), role('labelled run-on 3-prime end'))))
    graph.react('run_on', 'Extend engaged polymerases with ' + label_name, StepKind.RUN_ON, ((nuclei, InputRole.TEMPLATE), (label, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)), (runon,))
    preparation = graph.input('rna_preparation', 'TRIzol extraction reagent', MaterialKind.CONDITION)
    aqueous = graph.product('aqueous_runon_rna', 'RNA-containing aqueous fraction',
                            MaterialKind.MOLECULAR, state=runon.state)
    preparation_wash = graph.product('rna_preparation_wash', 'Excluded extraction fractions', MaterialKind.WASTE)
    graph.react('extract_rna', 'Extract unfragmented run-on RNA', StepKind.EXTRACTION,
                ((runon, InputRole.TEMPLATE), (preparation, InputRole.CONDITION)),
                (aqueous, preparation_wash))
    graph.discard(preparation_wash, 'Outside the retained aqueous RNA fraction.')
    ethanol = graph.input('runon_ethanol', 'Ethanol precipitation', MaterialKind.SELECTION)
    precipitated = graph.product('precipitated_rna', 'Precipitated run-on RNA',
                                 MaterialKind.MOLECULAR, state=aqueous.state)
    supernatant = graph.product('precipitation_waste', 'Excluded precipitation fraction', MaterialKind.WASTE)
    graph.react('precipitate_rna', 'Precipitate recovered run-on RNA', StepKind.CLEANUP,
                ((aqueous, InputRole.TEMPLATE), (ethanol, InputRole.SELECTION)),
                (precipitated, supernatant), changes_molecule=False)
    graph.discard(supernatant, 'Outside the retained RNA fraction.')
    column = graph.input('p30_column', 'Bio-Rad P-30 desalting column', MaterialKind.SELECTION)
    extracted = graph.product('extracted_runon_rna', 'Unfragmented desalted run-on RNA',
                              MaterialKind.MOLECULAR, state=precipitated.state)
    column_waste = graph.product('desalting_waste', 'Excluded desalting fraction', MaterialKind.WASTE)
    graph.react('desalt_rna', 'Desalt unfragmented RNA before affinity capture', StepKind.CLEANUP,
                ((precipitated, InputRole.TEMPLATE), (column, InputRole.SELECTION)),
                (extracted, column_waste), changes_molecule=False)
    graph.discard(column_waste, 'Outside the retained RNA fraction.')
    capture_label = 'streptavidin affinity reagent'
    capture = graph.input('runon_capture', capture_label, MaterialKind.SELECTION)
    enriched_view = Scene()
    enriched_view.strand('selected run-on RNA',
                         (role('capped or uncapped nascent 5′ end'), role('nascent RNA body')),
                         mod3='OH', label='Representative ligatable RNA')
    enriched_view.ligation_end('selected run-on RNA', 'nascent RNA body',
                               kind='single-strand', polarity='3-prime',
                               owner='substrate', text='Eligible RNA 3′ hydroxyl')
    enriched = graph.product('enriched_runon', 'affinity-enriched run-on RNA',
                             MaterialKind.MOLECULAR, state=enriched_view)
    unlabelled = graph.product('unlabelled_rna', 'RNA not extended in the run-on', MaterialKind.WASTE)
    graph.react('enrich_runon', 'Affinity-enrich labelled run-on RNA', StepKind.AFFINITY_CAPTURE, ((extracted, InputRole.TEMPLATE), (capture, InputRole.SELECTION)), (enriched, unlabelled))
    graph.discard(unlabelled, 'did not acquire the run-on affinity label')
    stock3 = Scene()
    donor = role('historical single-stranded Illumina adapter; sequence unassigned')
    stock3.strand('adapter donor', (donor,))
    stock3.ligation_end('adapter donor', donor.name, kind='single-strand',
                        polarity='5-prime', owner='adapter', text='Adapter donor 5′ end')
    ligated3 = _ligate_adapter(graph, 'three_prime', enriched,
                              molecule('3-prime-adapter-ligated capped-or-uncapped RNA',
                                       (role('capped or uncapped nascent 5-prime end'), role('nascent RNA body'),
                                        role('3-prime RNA adapter')),
                                       junctions=(('nascent RNA body', '3-prime RNA adapter', '3′ adapter attachment'),)),
                              'standard Illumina 3-prime RNA adapter (SOM; sequence/modifications unassigned)',
                              'T4 RNA ligase I (NEB), 6 h 20C in the SOM first-ligation passage; PRO-cap changes only the adapter',
                              AdapterLigationGeometry.known(
                                  'single-strand', enriched.state, stock3,
                                  statement='The named T4 RNA ligase I joins the adapter 5′ donor end '
                                            'to the run-on RNA 3′ hydroxyl. Exact donor bases, '
                                            'activation state and distal modification remain open.'),
                              adapter_state=stock3)
    ready3, joined3 = _three_prime_reference()
    graph.annotate(DetailView('three_prime_ligation',
        'INFERRED — Small RNA v1.5 candidate ligation-ready ends',
        'Illumina document 1000000002694 v22 specifies a 5′-preadenylated adapter with a '
        '3′ ddC block. The GEO sample refers to both versions in its shared extraction field.',
        state=ready3))
    graph.annotate(DetailView('three_prime_ligation',
        'INFERRED — Small RNA v1.5 candidate sealed junction',
        'In this candidate reaction the nascent RNA 3′ hydroxyl is joined to the adapter '
        'and the distal 3′ block remains. The historical occupied donor is unresolved.',
        state=joined3))
    enriched3 = graph.product('enriched_three_prime_ligated_rna', 'biotin-enriched 3-prime-adapter-ligated RNA', MaterialKind.MOLECULAR, state=ligated3.state)
    rejected3 = graph.product('rejected_three_prime_ligated_rna', 'unlabelled RNA removed after 3-prime ligation', MaterialKind.WASTE)
    graph.react('enrich_three_prime_ligated_rna', 'Re-enrich biotin-labelled RNA after 3-prime ligation', StepKind.AFFINITY_CAPTURE, ((ligated3, InputRole.TEMPLATE), (capture, InputRole.SELECTION)), (enriched3, rejected3))
    graph.discard(rejected3, 'lacks the run-on biotin label')
    phosphatase = graph.input('phosphatase', 'Antarctic phosphatase (original 2013)', MaterialKind.CATALYST)
    ap_view = _cap_selection_state('RNA with its cap retained after AP', 'cap')
    dephosphorylated = graph.product('dephosphorylated_rna', '3-prime-ligated RNA after uncapped-end blocking',
                                     MaterialKind.MOLECULAR, state=ap_view, inferred=True)
    graph.react('dephosphorylate', 'INFERRED — AP removes uncapped 5-prime phosphates while capped ends remain protected', StepKind.DEPHOSPHORYLATION, ((enriched3, InputRole.TEMPLATE), (phosphatase, InputRole.CATALYST)), (dephosphorylated,))
    tap = graph.input('tap', 'tobacco acid pyrophosphatase', MaterialKind.CATALYST)
    cap_selected = graph.product('cap_selected_rna', 'RNA mixture after TAP, with possible uncapped RNA carried along',
                                 MaterialKind.MOLECULAR,
                                 state=_cap_selection_state('Decapped RNA with 5′ phosphate', 'P'))
    graph.react('decap', 'INFERRED — TAP creates ligatable ends from capped RNA; uncapped 5-prime-OH class remains', StepKind.CHEMICAL_CONVERSION,
        ((dephosphorylated, InputRole.TEMPLATE), (tap, InputRole.CATALYST)), (cap_selected,))
    ethanol = graph.input('tap_ethanol', 'Ethanol precipitation', MaterialKind.SELECTION)
    recovered = graph.product('tap_recovered', 'RNA recovered after TAP, with class recovery unassigned',
                              MaterialKind.MOLECULAR, state=cap_selected.state)
    waste = graph.product('tap_supernatant', 'Excluded precipitation supernatant', MaterialKind.WASTE)
    graph.react('recover_tap', 'Precipitate RNA after TAP treatment', StepKind.CLEANUP,
                ((cap_selected, InputRole.TEMPLATE), (ethanol, InputRole.SELECTION)),
                (recovered, waste), changes_molecule=False)
    graph.discard(waste, 'Excluded by precipitation; molecular composition unassigned.')
    ligated5 = _ligate_adapter(graph, 'five_prime', recovered, _cap_ligation_product(),
                              'standard Illumina 5′ RNA adapter',
                              '5-prime ligation enzyme; not named in the original SOM',
                              _cap_ligation_geometry(), adapter_state=ADAPTER_5,
                              source=ADAPTER_5_SOURCE)
    enriched5 = graph.product('enriched_five_prime_ligated_rna', 'biotin-enriched RNA with both adapters', MaterialKind.MOLECULAR, state=ligated5.state)
    rejected5 = graph.product('rejected_five_prime_ligated_rna', 'unlabelled RNA removed after 5-prime ligation', MaterialKind.WASTE)
    graph.react('enrich_five_prime_ligated_rna', 'Re-enrich biotin-labelled RNA after 5-prime ligation', StepKind.AFFINITY_CAPTURE, ((ligated5, InputRole.TEMPLATE), (capture, InputRole.SELECTION)), (enriched5, rejected5))
    graph.discard(rejected5, 'lacks the run-on biotin label')
    rt_primer = graph.input('rt_primer', 'original standard Illumina RT primer (25 pmol); exact sequence unassigned; excess also primes PCR', MaterialKind.OLIGO)
    rt = graph.input('reverse_transcriptase', 'source reverse-transcription enzyme', MaterialKind.CATALYST)
    copied_adapter = Segment('Copied 5′ RNA adapter',
                             revcomp(ADAPTER_5.top.replace('U', 'T')), inferred=True)
    copied_strand = Construct((role('original primer-derived region unassigned'),
                              role('reverse-transcribed nascent RNA'), copied_adapter),
                             name='Selected first strand reaching the 5′ RNA adapter')
    rt_preparation = Scene()
    rt_preparation.strand('cDNA', copied_strand.segments, label=copied_strand.name)
    rt_preparation.strand('RNA template', enriched5.state.strands['ligated RNA'].segs,
                          label='Co-carried adapter-bearing RNA. Occupancy after RT is unassigned.')
    _show_uncapped_class(rt_preparation)
    cdna = graph.product('cdna', 'PRO-cap first-strand RT preparation', MaterialKind.MOLECULAR,
                         state=rt_preparation, inferred=True)
    excess_rt_primer = graph.product(
        'excess_rt_primer', 'Unincorporated RT primer remaining in the RT reaction',
        MaterialKind.OLIGO)
    graph.react('reverse_transcribe', 'INFERRED — selected cDNA copy from the original standard Illumina RT reaction', StepKind.REVERSE_TRANSCRIPTION,
        ((enriched5,InputRole.TEMPLATE),(rt_primer,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),(cdna,excess_rt_primer))
    reference_template = Construct((
        Segment('Illumina 5′ RNA adapter', ADAPTER_5.top.replace('U', 'T'), inferred=True),
        enriched5.state.strands['ligated RNA'].segs[1],
        Segment('Small RNA v1.5 3′ adapter body', il.P7_RC, inferred=True),
    ), name='Candidate v1.5 ligated RNA, with U represented as T for the pairing calculation')
    reference_primer = Construct((
        Segment('Small RNA v1.5 RT primer', 'CAAGCAGAAGACGGCATACGA', inferred=True),
    ))
    reference_copy = PrimerExtension(
        reference_template, reference_primer, len(reference_primer),
        'The vendor v1.5 RT primer pairs to the candidate 3′ adapter body and can copy '
        'through the 5′ RNA adapter. This is conditional on both candidate kit components '
        'being present in the selected PRO-cap preparation.',
        template_mod3='ddC',
    )
    graph.annotate(DetailView('reverse_transcribe', 'INFERRED — conditional v1.5 RT contact',
                              reference_copy.statement, state=reference_copy))
    trial_mixture = Scene()
    trial_mixture.strand('trial first strand', copied_strand.segments,
                         label='Representative first-strand DNA in the trial aliquot')
    trial_mixture.strand('carried RNA', rt_preparation.strands['RNA template'].segs,
                         label='Co-carried RNA in the trial aliquot. Its fate is unassigned.')
    trial_mixture.strand('possible excess primer', [
        role('Co-carried unincorporated RT primer; role in trial PCR unassigned'),
    ])
    trial = graph.product('trial_pcr_aliquot', 'RT mixture aliquot removed for trial amplification',
                          MaterialKind.MOLECULAR, state=trial_mixture, inferred=True)
    production = graph.product(
        'production_rt_remainder', 'RT product retained for library PCR',
        MaterialKind.MOLECULAR, state=cdna.state, inferred=True,
    )
    carried_primer = graph.product(
        'production_rt_primer', 'Excess RT primer carried into production PCR',
        MaterialKind.OLIGO)
    graph.react('allocate_rt', 'Remove an RT-product aliquot for trial amplification',
                StepKind.SPLIT, ((cdna, InputRole.TEMPLATE), (excess_rt_primer, InputRole.TEMPLATE)),
                (trial, production, carried_primer),
                changes_molecule=False)
    trial_forward = graph.input('trial_forward', 'Trial PCR forward primer contribution',
                                MaterialKind.OLIGO)
    trial_reverse = graph.input('trial_reverse', 'Trial PCR reverse primer contribution',
                                MaterialKind.OLIGO)
    trial_mix = graph.input('trial_mix', 'Trial PCR polymerase contribution', MaterialKind.CATALYST)
    trial_products = graph.product('trial_pcr_products', 'Trial amplification products for assessment',
                                   MaterialKind.MOLECULAR)
    graph.react('trial_pcr', 'Amplify the separate RT-product trial aliquot', StepKind.PCR,
                ((trial, InputRole.TEMPLATE), (trial_forward, InputRole.STRUCTURAL),
                 (trial_reverse, InputRole.STRUCTURAL), (trial_mix, InputRole.CATALYST)),
                (trial_products,), geometry=PCRGeometry.unavailable(
                    trial.state, reason='The original specifies trial amplification. '
                    'Trial reagent identities, primer positions and products remain unassigned.'))
    cycle_choice = graph.product('production_cycle_choice', 'Production cycle count selected by the trial',
                                 MaterialKind.CONDITION)
    trial_assay = graph.product('trial_assessment', 'Trial amplification assessment', MaterialKind.QC)
    graph.react('assess_trial', 'Use the trial amplification to select the production cycle count',
                StepKind.GENERIC, ((trial_products, InputRole.TEMPLATE),),
                (trial_assay, cycle_choice), changes_molecule=False)
    graph.mark_terminal(Terminal(trial_assay.id, Disposition.QC, 'Analytical material from the trial PCR.'))
    pcr_reverse = graph.input('pcr_reverse', 'second PCR primer for PRO-cap; SOM names GX1 or RPI-index for PRO-seq, PRO-cap identity unassigned', MaterialKind.OLIGO)
    polymerase = graph.input('pcr_polymerase', 'Phusion polymerase (original SOM)', MaterialKind.CATALYST)
    library = graph.product('library', final.name, MaterialKind.LIBRARY, state=final)
    graph.react('library_pcr', 'Amplify retained RT product for the trial-selected 12–18 cycles', StepKind.PCR,
        ((production,InputRole.TEMPLATE),(carried_primer,InputRole.STRUCTURAL),(pcr_reverse,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST),
         (cycle_choice, InputRole.CONDITION)),(library,),
        geometry=PCRGeometry.unavailable(production.state,reason='The selected first strand carries '
            'the copied 5′ RNA adapter and directly supplies the production template. The trial assessment controls cycle choice. The original PRO-cap primer orders, occupied contacts '
            'and selected indexing variant remain unassigned. The carried primer is the RT primer; '
            'the trial only supplies the cycle decision.'),
        source=SOURCE)
    v15_primer2 = Construct((
        Segment('Illumina Small RNA PCR Primer 2',
                'AATGATACGGCGACCACCGACAGGTTCAGAGTTCTACAGTCCGA', inferred=True),
    ))
    first_pcr_copy = PrimerExtension(
        reference_copy.product('Conditional standard PRO-cap RT product'),
        v15_primer2, 21,
        'The v1.5 PCR Primer 2 reference pairs with the copied 5′ RNA adapter '
        'in the retained first strand. The vendor reference and sample kit name '
        'leave original primer occupancy and the full pair unresolved.',
    )
    graph.annotate(DetailView('library_pcr', 'INFERRED — conditional v1.5 PCR Primer 2 contact',
                              first_pcr_copy.statement, state=first_pcr_copy))
    rt_primer_contact = PrimerExtension(
        first_pcr_copy.product('Conditional PCR Primer 2 daughter'),
        reference_primer, len(reference_primer),
        'If the standard kit comparator applies and the daughter reaches the RT-primer '
        'interval, excess primer from the same RT stock can act at the reciprocal site.',
    )
    graph.annotate(DetailView('library_pcr', 'INFERRED — carried RT-primer contact on a later copy',
                              rt_primer_contact.statement, state=rt_primer_contact.rows()))
    graph.annotate(DetailView(
        'assess_trial', 'Later mammalian PRO-cap cycle-selection reference',
        'Mahat et al. 2016, steps 93–105, uses four-fold dilutions of the RT trial portion '
        'and 21 analytical amplification cycles. The remaining RT stock supplies full-scale PCR '
        'with the cycle choice from the trial. The comparator uses the PRO-cap RTP at reverse '
        'transcription in step 84. The original 2013 trial conditions and standard Illumina '
        'primer choice remain open.',
        state=trial.state,
    ))
    page = graph.input('page_selection','source PAGE library purification',MaterialKind.SELECTION)
    purified = graph.product('purified_library',final.name,MaterialKind.LIBRARY,state=final)
    excluded = graph.product('page_excluded','material outside selected PAGE library band',MaterialKind.WASTE)
    graph.react('purify_library','PAGE-purify amplified library',StepKind.CLEANUP,
        ((library,InputRole.TEMPLATE),(page,InputRole.SELECTION)),(purified,excluded))
    graph.discard(excluded,'Original SOM reports PAGE purification; exact excluded molecular species unassigned.')
    graph.sequence(purified,SequencingPlan(library=final,limitation=SEQUENCING_UNAVAILABLE))
    graph.declare_reviewed_scope((
        'nuclei','labelled_ntp','engaged_polymerase','run_on','rna_preparation','extract_rna','runon_ethanol','precipitate_rna','p30_column','desalt_rna','runon_capture','enrich_runon',
        'three_prime_adapter','three_prime_ligase','three_prime_ligation','enrich_three_prime_ligated_rna',
        'phosphatase','dephosphorylate','tap','decap','tap_ethanol','recover_tap',
        'five_prime_adapter','five_prime_ligase','five_prime_ligation',
        'enrich_five_prime_ligated_rna','rt_primer','reverse_transcriptase','reverse_transcribe',
        'trial_pcr_aliquot','production_rt_remainder','allocate_rt',
        'trial_forward','trial_reverse','trial_mix','trial_pcr','assess_trial','production_cycle_choice',
        'pcr_reverse','pcr_polymerase','library_pcr','library','page_selection','purified_library','purify_library'),source)
    return graph.require_publishable()
