"""Original2013 PRO-cap source-owned graph; later chemistry is comparator only."""
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, revcomp
import illumina as il
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind, Terminal
from protocol_model import molecule, role
import seqprimers as sp

TITLE = 'PRO-cap — original 2013 capped precision run-on sequencing'
NOTES = '01_pro_cap.html'
SOURCE = '<a href="https://doi.org/10.1126/science.1229386">Kwak et al., Science (2013)</a>; original author-hosted SOM contains both PRO-seq and PRO-cap.'
CAVEAT = (
    "GSM1032759's sample-specific description names Small RNA v1.5. "
    "The 3′ adapter, RT/PCR primers and final library are inferred for that sample from the "
    "Illumina v1.5 oligo table and the original PRO-cap supplement. The shared GEO extraction "
    "field mentions TruSeq as well. The original branch omits fragmentation and uses AP before TAP. "
    "A co-retained uncapped 5′-OH RNA class is possible."
)
FINAL_CAPTION = "Inferred Small RNA v1.5 library for the original Drosophila S2 sample GSM1032759."
SEQUENCING_UNAVAILABLE = (
    "The inferred v1.5 sequencing-primer position is computed from the vendor oligo order. "
    "The original loaded primer and acquired cycle count are unverified."
)
PCR_PRIMER_EXCEPTIONS = {}

# Later2016 Table1 comparator declarations, deliberately not primary graph inputs.
RA3_2016 = il.TRUSEQ_SMALL_RNA_RA3.replace('T','U')
RA5_2016 = il.TRUSEQ_SMALL_RNA_RA5.replace('T','U')
RTP_2016 = 'G' + revcomp(il.TRUSEQ_SMALL_RNA_RA3)
RP1_2016 = il.P5 + il.TRUSEQ_SMALL_RNA_RA5[:21]
RPI_2016 = il.P7 + 'N'*6 + 'GTGACTGGAGTTCCTTGGCACCCGAGAATTCCA'

# Original SOM names the standard Illumina 5′ adapter. GEO GSM1032759
# identifies Small RNA Preparation v1.5, which shares this sequence with TruSeq.
V15_SOURCE = (
    '<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1032759">GSM1032759</a>, '
    'Description; Illumina <a href="https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsSmallRNA.htm">'
    'Small RNA v1 and v1.5 oligonucleotide sequences</a>.'
)
ADAPTER_5 = Segment('standard Illumina 5′ RNA adapter', il.TRUSEQ_SMALL_RNA_RA5.replace('T', 'U'), 'r1')
NAS_CAPPED = role('cap-origin nascent RNA')
NAS_UNCAPPED = role('uncapped nascent RNA', inferred=True)
ADAPTER_3_REGION = Segment("Small RNA v1.5 3′ adapter", il.P7_RC, "p7", inferred=True)
RT_PRIMER = Construct((Segment("v1.5 RT / PCR Primer 1", "CAAGCAGAAGACGGCATACGA",
                                "p7", inferred=True),), name="v1.5 RT / PCR Primer 1")
PCR_PRIMER_2 = Construct((Segment("v1.5 PCR Primer 2",
                                   "AATGATACGGCGACCACCGACAGGTTCAGAGTTCTACAGTCCGA",
                                   "p5", inferred=True),), name="v1.5 PCR Primer 2")
SEQ_PRIMERS = (sp.SeqPrimer("Read 1", "Inferred v1.5 sequencing primer",
                           "CGACAGGTTCAGAGTTCTACAGTCCGACGATC"),)


def _final_library(daughter):
    primer, continuation, insert, *right = daughter
    return Construct((
        primer,
        Segment("5′ adapter continuation", continuation.top, "r1", inferred=True),
        Segment("cap-origin nascent RNA", insert.top, placeholder=True),
        Segment("v1.5 3′ adapter", "".join(segment.top for segment in right), "p7", inferred=True),
    ), name=FINAL_CAPTION)


def _show_uncapped_class(scene):
    scene.strand('possible uncapped RNA', (NAS_UNCAPPED, ADAPTER_3_REGION), mod5='OH', mod3='ddC',
                 label='INFERRED — co-carried uncapped RNA')
    scene.junction('possible uncapped RNA', NAS_UNCAPPED.name, ADAPTER_3_REGION.name,
                   'retained 3′ adapter junction')


def _cap_selection_state(label, end):
    scene = Scene()
    scene.strand('cap-origin RNA', (NAS_CAPPED, ADAPTER_3_REGION), mod5=end, mod3='ddC', label=label)
    scene.junction('cap-origin RNA', NAS_CAPPED.name, ADAPTER_3_REGION.name,
                   'retained 3′ adapter junction')
    _show_uncapped_class(scene)
    return scene


def _cap_ligation_product():
    scene = Scene()
    scene.strand('ligated RNA', (ADAPTER_5, NAS_CAPPED, ADAPTER_3_REGION),
                 label='5′-adapter-ligated RNA', mod3='ddC')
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
                    *, adapter_state=None, source=None, inferred=False):
    adapter = graph.input(end + '_adapter', adapter_label, MaterialKind.ADAPTER,
                          state=adapter_state, source=source, inferred=inferred)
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
    stock3.strand("v1.5 3′ adapter", (ADAPTER_3_REGION,), mod5="rApp", mod3="ddC")
    stock3.ligation_end("v1.5 3′ adapter", ADAPTER_3_REGION.name, kind="single-strand",
                        polarity="5-prime", owner="adapter", text="Inferred v1.5 adapter 5′ rApp")
    ligated3_view = Scene()
    ligated3_view.strand("3′-ligated RNA",
                        (*enriched_view.strands["selected run-on RNA"].segs, ADAPTER_3_REGION),
                        mod3="ddC", label="Inferred v1.5 3′ ligation product")
    ligated3_view.junction("3′-ligated RNA", "nascent RNA body", ADAPTER_3_REGION.name,
                           "sealed 3′ adapter junction")
    ligated3 = _ligate_adapter(
        graph, "three_prime", enriched, ligated3_view,
        "Inferred Small RNA v1.5 3′ adapter",
        "T4 RNA ligase I (NEB) in the original first-ligation passage",
        AdapterLigationGeometry.known(
            "single-strand", enriched.state, stock3,
            statement="Inferred v1.5 donor: the RNA 3′ hydroxyl joins the preadenylated donor "
                      "and the distal ddC block remains.",
        ), adapter_state=stock3, source=V15_SOURCE, inferred=True,
    )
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
                              source=V15_SOURCE)
    enriched5 = graph.product('enriched_five_prime_ligated_rna', 'biotin-enriched RNA with both adapters', MaterialKind.MOLECULAR, state=ligated5.state)
    rejected5 = graph.product('rejected_five_prime_ligated_rna', 'unlabelled RNA removed after 5-prime ligation', MaterialKind.WASTE)
    graph.react('enrich_five_prime_ligated_rna', 'Re-enrich biotin-labelled RNA after 5-prime ligation', StepKind.AFFINITY_CAPTURE, ((ligated5, InputRole.TEMPLATE), (capture, InputRole.SELECTION)), (enriched5, rejected5))
    graph.discard(rejected5, 'lacks the run-on biotin label')
    rt_primer = graph.input("rt_primer", "Inferred v1.5 RT / PCR Primer 1", MaterialKind.OLIGO,
                            state=RT_PRIMER, source=V15_SOURCE, inferred=True)
    rt = graph.input("reverse_transcriptase", "source reverse-transcription enzyme", MaterialKind.CATALYST)
    ligated_template = enriched5.state.strands["ligated RNA"]
    reference_copy = PrimerExtension(
        Construct(ligated_template.segs, name="v1.5 adapter-bearing RNA"),
        RT_PRIMER, len(RT_PRIMER), "Inferred v1.5 RT primer contact on the 3′ adapter.",
        template_mod3=ligated_template.mod3,
    )
    copied_strand = reference_copy.product("Inferred v1.5 first-strand cDNA")
    rt_preparation = Scene()
    rt_preparation.strand("cDNA", copied_strand.segments, label=copied_strand.name)
    rt_preparation.strand("RNA template", enriched5.state.strands["ligated RNA"].segs,
                          mod3="ddC", label="Co-carried RNA; occupancy after RT is unassigned")
    _show_uncapped_class(rt_preparation)
    cdna = graph.product("cdna", "PRO-cap first-strand RT preparation", MaterialKind.MOLECULAR,
                         state=rt_preparation, inferred=True)
    excess_rt_primer = graph.product("excess_rt_primer", "Unincorporated RT primer",
                                     MaterialKind.OLIGO, state=RT_PRIMER, inferred=True)
    graph.react("reverse_transcribe", "Copy the RNA from the inferred v1.5 RT primer",
                StepKind.REVERSE_TRANSCRIPTION,
                ((enriched5, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL),
                 (rt, InputRole.CATALYST)), (cdna, excess_rt_primer))
    graph.annotate(DetailView("reverse_transcribe", "Inferred v1.5 RT contact",
                              reference_copy.statement, state=reference_copy))
    trial_mixture = Scene()
    trial_mixture.strand('trial first strand', copied_strand.segments,
                         label='Representative first-strand DNA in the trial aliquot')
    trial_mixture.strand('carried RNA', rt_preparation.strands['RNA template'].segs,
                         label='Co-carried RNA in the trial aliquot. Its fate is unassigned.')
    trial = graph.product('trial_pcr_aliquot', 'RT mixture aliquot removed for trial amplification',
                          MaterialKind.MOLECULAR, state=trial_mixture, inferred=True)
    production = graph.product(
        'production_rt_remainder', 'RT product retained for library PCR',
        MaterialKind.MOLECULAR, state=cdna.state, inferred=True,
    )
    carried_primer = graph.product(
        'production_rt_primer', 'Excess RT primer carried into production PCR',
        MaterialKind.OLIGO, state=RT_PRIMER, inferred=True)
    trial_forward = graph.product('trial_rt_primer', 'Excess RT primer carried into the trial aliquot',
                                  MaterialKind.OLIGO, state=RT_PRIMER, inferred=True)
    graph.react('allocate_rt', 'Remove an RT-product aliquot for trial amplification',
                StepKind.SPLIT, ((cdna, InputRole.TEMPLATE), (excess_rt_primer, InputRole.TEMPLATE)),
                (trial, production, carried_primer, trial_forward),
                changes_molecule=False)
    trial_reverse = graph.input('trial_reverse', 'Inferred v1.5 PCR Primer 2 for the trial PCR',
                                MaterialKind.OLIGO, state=PCR_PRIMER_2, source=V15_SOURCE,
                                inferred=True)
    trial_mix = graph.input('trial_mix', 'Phusion polymerase (original SOM)', MaterialKind.CATALYST)
    trial_contact = StrandPCRGeometry(
        trial.state,
        (PCRStrandContact("trial first strand", trial_reverse.id, PCR_PRIMER_2, 21),),
        "INFERRED — the trial sets the cycle number for the final PCR, so it is drawn with the "
        "final pair: the carried RT primer and v1.5 PCR Primer 2, which lands on the copied "
        "5′ adapter of the first-strand cDNA.",
    )
    trial_copy, = trial_contact.bindings()
    trial_products = graph.product('trial_pcr_products', 'Trial amplification products for assessment',
                                   MaterialKind.MOLECULAR,
                                   state=_final_library(trial_copy.product("Inferred trial PCR daughter")),
                                   inferred=True)
    graph.react('trial_pcr', 'Amplify the separate RT-product trial aliquot', StepKind.PCR,
                ((trial, InputRole.TEMPLATE), (trial_forward, InputRole.STRUCTURAL),
                 (trial_reverse, InputRole.STRUCTURAL), (trial_mix, InputRole.CATALYST)),
                (trial_products,), geometry=trial_contact)
    cycle_choice = graph.product('production_cycle_choice', 'Production cycle count selected by the trial',
                                 MaterialKind.CONDITION)
    trial_assay = graph.product('trial_assessment', 'Trial amplification assessment', MaterialKind.QC)
    graph.react('assess_trial', 'Use the trial amplification to select the production cycle count',
                StepKind.GENERIC, ((trial_products, InputRole.TEMPLATE),),
                (trial_assay, cycle_choice), changes_molecule=False)
    graph.mark_terminal(Terminal(trial_assay.id, Disposition.QC, 'Analytical material from the trial PCR.'))
    pcr_reverse = graph.input("pcr_reverse", "Inferred v1.5 PCR Primer 2", MaterialKind.OLIGO,
                              state=PCR_PRIMER_2, source=V15_SOURCE, inferred=True)
    polymerase = graph.input('pcr_polymerase', 'Phusion polymerase (original SOM)', MaterialKind.CATALYST)
    pcr_contact = StrandPCRGeometry(
        production.state,
        (PCRStrandContact("cDNA", pcr_reverse.id, PCR_PRIMER_2, 21),),
        "Inferred v1.5 PCR Primer 2 lands on the copied 5′ adapter of the first-strand cDNA.",
    )
    first_pcr_copy, = pcr_contact.bindings()
    daughter = first_pcr_copy.product("Inferred PCR Primer 2 daughter")
    final = _final_library(daughter)
    library = graph.product("library", final.name, MaterialKind.LIBRARY, state=final, inferred=True)
    graph.react("library_pcr", "Amplify retained RT product for the trial-selected 12–18 cycles",
                StepKind.PCR,
                ((production, InputRole.TEMPLATE), (carried_primer, InputRole.STRUCTURAL),
                 (pcr_reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                 (cycle_choice, InputRole.CONDITION)), (library,), geometry=pcr_contact, source=SOURCE)
    rt_primer_contact = PrimerExtension(
        daughter, RT_PRIMER, len(RT_PRIMER),
        "The carried RT primer binds the reciprocal site on the inferred PCR daughter.",
    )
    graph.annotate(DetailView("library_pcr", "Inferred carried RT-primer contact",
                              rt_primer_contact.statement, state=rt_primer_contact))
    graph.annotate(DetailView(
        'assess_trial', 'Later mammalian PRO-cap cycle-selection reference',
        'Mahat et al. 2016, steps 93–105, uses four-fold dilutions of the RT trial portion '
        'and 21 analytical amplification cycles. The remaining RT stock supplies full-scale PCR '
        'with the cycle choice from the trial. The comparator uses the PRO-cap RTP at reverse '
        'transcription in step 84. The 2013 SOM does not print the trial cycle numbers.',
        state=trial.state,
    ))
    page = graph.input('page_selection','source PAGE library purification',MaterialKind.SELECTION)
    purified = graph.product('purified_library',final.name,MaterialKind.LIBRARY,state=final)
    excluded = graph.product('page_excluded','material outside selected PAGE library band',MaterialKind.WASTE)
    graph.react('purify_library','PAGE-purify amplified library',StepKind.CLEANUP,
        ((library,InputRole.TEMPLATE),(page,InputRole.SELECTION)),(purified,excluded))
    graph.discard(excluded,'Original SOM reports PAGE purification; exact excluded molecular species unassigned.')
    graph.sequence(purified, SequencingPlan(library=final, primers=SEQ_PRIMERS,
                                           acquired_roles=("Read 1",), limitation=SEQUENCING_UNAVAILABLE))
    graph.declare_reviewed_scope((
        'nuclei','labelled_ntp','engaged_polymerase','run_on','rna_preparation','extract_rna','runon_ethanol','precipitate_rna','p30_column','desalt_rna','runon_capture','enrich_runon',
        'three_prime_adapter','three_prime_ligase','three_prime_ligation','enrich_three_prime_ligated_rna',
        'phosphatase','dephosphorylate','tap','decap','tap_ethanol','recover_tap',
        'five_prime_adapter','five_prime_ligase','five_prime_ligation',
        'enrich_five_prime_ligated_rna','rt_primer','reverse_transcriptase','reverse_transcribe',
        'trial_pcr_aliquot','production_rt_remainder','allocate_rt',
        'trial_rt_primer','trial_reverse','trial_mix','trial_pcr','assess_trial','production_cycle_choice',
        'pcr_reverse','pcr_polymerase','library_pcr','library','page_selection','purified_library','purify_library'),source)
    return graph.require_publishable()
