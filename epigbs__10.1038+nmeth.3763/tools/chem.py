"""epiGBS (van Gurp et al. 2016): PstI GBS with methylated adapters, nick translation and bisulfite.

The published Online Methods, Supplementary Figures 1, 3 and 9 and the companion lab
protocol define the route. No GBS constructor or final library recipe is inherited.
"""
from dataclasses import dataclass, replace
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
import illumina as il
from chemdraw import Scene, Segment, revcomp, feature, Construct
from protocol_graph import (DetailView, Disposition, ProtocolGraph, Terminal,
                            MaterialKind as K, InputRole as R,
                            StepKind as S, SequencingPlan, SourceItem,
                            SourceClaim, SourceCoverage, SourceDiscrepancy)
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PrimerExtension

SOURCE = ('van Gurp et al. 2016 Nat. Methods 13:322, doi:10.1038/nmeth.3763, published Online Methods '
          '(user_epigbs_nmeth.3763.pdf, read 2026-12-20) and SI MOESM158 Figures S1, S3 and S9')
METHODS = ('Published epiGBS Online Methods: Restriction digestion, Adaptor ligation, Cleanup and size '
           'selection, Nick translation, Bisulfite treatment, EpiGBS PCR and sequencing')
LAB_PROTOCOL = 'Wagemaker et al., EpiGBS lab protocol (2016), DOI 10.1038/protex.2016.006'
COMMON = 'C' + il.PE_READ2_ARM
# FigS1a A1 and B1 are selected inventory examples, not assigned study samples.
BARCODE = 'AACT'
CODE_A = feature('epigbs.sample.a', 'sample_index', 'fixed', note='FigS1a A1 component example, no sample assignment.')
CODE_B = feature('epigbs.sample.b', 'sample_index', 'fixed', note='FigS1a B1 component example, no sample assignment.')
SOURCE_OLIGO_EXCEPTIONS = {
    'adapter_b': 'Published MOESM158 original FigS1p1 is image-only. Coordinator and independent reader rendered the original, checked all six complete ordering/PCR rows, and verified B top = AACT + AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAG; B bottom = CTCGGCATTCCTGCTGAACCGCTCTTCCGATCT + AGTT + TGCA. Only these two failed text matches are exempt; A/PCR strands remain checked. All adapter C residues are5mC and5primeOH retained; A1/B1 are inventory examples, not an assigned sample pair. No synthetic extracted-text twin, absence claim or geometry exemption.'
}

@dataclass(frozen=True)
class SelectedAdapterRepair:
    """Conditional source-selected class, not repair efficiency or an enzyme simulator."""
    ends: tuple[str, str]
    genomic_marks: tuple = ()
    repaired: bool = False

    def __post_init__(self):
        if len(self.ends) != 2 or any(x not in {'A', 'B'} for x in self.ends):
            raise ValueError('Both adapter identities are required')

    def nick_translate_selected(self):
        if self.repaired:
            raise ValueError('Select an unrepaired precursor, not an already repaired class')
        return replace(self, repaired=True)

    @property
    def adapter_cytosine_class(self):
        return '5mC: original oligos and source selected replacement nucleotides'

    @property
    def genomic_methylation(self):
        return self.genomic_marks

def classes():
    # Both orientations and homotypic ends persist; no perfect AB selection.
    return tuple(SelectedAdapterRepair(x) for x in (('A','A'),('A','B'),('B','A'),('B','B')))

def adapter(which):
    sc = Scene()
    if which == 'A':
        sc.strand('top', [Segment('Read1 body',il.TRUSEQ_READ1), Segment('A1 sample index',BARCODE,feature=CODE_A), Segment('PstI cohesive end','TGCA')], mod5='OH')
        sc.anneal('bottom', [Segment('A1 index complement',revcomp(BARCODE),feature=CODE_A), Segment('Read1 complementary body',revcomp(il.TRUSEQ_READ1))], to='top', pair=('Read1 complementary body','Read1 body'), mod5='OH')
        sc.ligation_end('top','PstI cohesive end',kind='cohesive',polarity='3-prime',owner='adapter')
    elif which == 'B':
        sc.strand('top',[Segment('B1 sample index',BARCODE,feature=CODE_B),Segment('common complementary body',revcomp(COMMON))],mod5='OH')
        sc.anneal('bottom',[Segment('common body',COMMON),Segment('B1 index complement',revcomp(BARCODE),feature=CODE_B),Segment('PstI cohesive end','TGCA')],to='top',pair=('common body','common complementary body'),mod5='OH')
        sc.ligation_end('bottom','PstI cohesive end',kind='cohesive',polarity='3-prime',owner='adapter')
    else:
        raise ValueError('Explicit source adapter A or B required')
    return sc

@dataclass(frozen=True)
class MethylatedAdapterInventory:
    name: str
    cytosines: str = 'Every C in both source ordering oligos is 5-methyl-C, including barcode/cohesive-end C'
    ends: str = '5primeOH; source oligos unphosphorylated'

def psti_fragment():
    """Representative fragment with a PstI cut at each end and unknown insert."""
    def strand_parts():
        return [
            Segment('PstI paired 5′ boundary', 'G'),
            Segment('unknown paired insert', 'NN', placeholder=True),
            Segment('PstI paired 3′ boundary', 'C'),
            Segment('PstI 3′ overhang', 'TGCA'),
        ]

    sc = Scene()
    sc.strand('genomic strand', strand_parts(), mod5='P', mod3='OH')
    sc.anneal('genomic complement', strand_parts(), to='genomic strand',
              pair=('unknown paired insert', 'unknown paired insert'), mod5='P', mod3='OH')
    for strand in ('genomic strand', 'genomic complement'):
        sc.ligation_end(strand, 'PstI 3′ overhang', kind='cohesive',
                        polarity='3-prime', owner='substrate')
    sc.note('genomic strand', 'Representative two-cut fragment. Insert length and digestion yield vary.')
    return sc


def nick_translation_contact(*, repaired=False):
    """The local strand arrangement drawn in published Figure S9."""
    adapter_body = 'CTAACG'
    cohesive_overlap = 'TGCA'
    genomic_boundary = 'G'
    sc = Scene()
    sc.strand('template', [
        Segment('adapter interval', adapter_body),
        Segment('PstI overlap', cohesive_overlap),
        Segment('genomic boundary base', genomic_boundary),
        Segment('unknown genomic DNA', 'NN', placeholder=True),
    ], label='Figure S9 continuous template')
    sc.junction('template', 'PstI overlap', 'genomic boundary base', 'ligated strand')
    genomic_parts = [
        Segment('unknown genomic complement', 'NN', placeholder=True),
        Segment('genomic boundary complement', revcomp(genomic_boundary)),
        Segment('paired genomic 3′ tract', revcomp(cohesive_overlap)),
    ]
    adapter_part = Segment('replaced adapter interval' if repaired else 'original adapter interval',
                           revcomp(adapter_body))
    if repaired:
        sc.anneal('repaired strand', [*genomic_parts,adapter_part], to='template',
                  pair=('paired genomic 3′ tract','PstI overlap'),
                  label='Selected repaired strand; replacement C is 5mC')
    else:
        sc.anneal('genomic strand', genomic_parts, to='template',
                  pair=('paired genomic 3′ tract','PstI overlap'), mod3='OH',
                  label='Genomic 3′-OH fragment')
        sc.anneal('unsealed adapter strand', [adapter_part], to='template',
                  pair=('original adapter interval','adapter interval'), mod5='OH',
                  label='Unsealed adapter 5′-OH')
    return sc


def selected_pcr_template():
    """One successfully repaired A/B strand after bisulfite, with the insert unresolved."""
    a = adapter('A').strands['top'].segs
    b = adapter('B').strands['top'].segs
    sc = Scene()
    sc.strand('selected A-to-B converted strand', [
        *a,
        Segment('converted genomic interval and genomic-side junction',
                '[converted genomic DNA]', placeholder=True),
        *b,
    ])
    return sc

def first_pcr_contact(template_state=None):
    """Check the priming contact on the selected converted A-to-B strand."""
    if template_state is None:
        template_state = selected_pcr_template()
    selected_strand = template_state.strands['selected A-to-B converted strand']
    template = Construct(selected_strand.segs, name='Selected recovered A-to-B strand')
    return PrimerExtension(
        template, Construct([Segment('PE-PCR 2', il.PE_PCR_PRIMER_2)]),
        len(selected_strand.segs[-1]),
        'The printed PE-PCR 2 primer lands on the B-side arm of the selected converted strand.',
    )


def opaque(g,key,x,label,kind=S.MAGIC,*,state=None):
    catalytic = kind == S.DIGESTION
    stock=g.input(key+'_condition','Source-defined operation; exact conditions in unreviewed main Methods',K.CATALYST if catalytic else K.CONDITION)
    out=g.product(key+'_product',label+'; original molecules, incomplete products and reagent companions retained until an actual workup',K.MOLECULAR,state=state)
    kw={'reason':'Opaque source gap: intervening operations, if any, are unreviewed; no cleanup, aliquot allocation or intervening reaction is asserted.'} if kind==S.MAGIC else {}
    g.react(key,label,kind,((x,R.TEMPLATE),(stock,R.CATALYST if catalytic else R.CONDITION)),(out,),**kw)
    return out

def native_cleanup(g, key, precursor, caption, method, retained, *, state=None,
                   source=LAB_PROTOCOL, inferred=False):
    stock = g.input(key + '_condition', method, K.CONDITION, inferred=inferred)
    selected = g.product(key + '_product', retained, K.MOLECULAR, state=state,
                         inferred=inferred)
    excluded = g.product(key + '_excluded', 'Material excluded by this workup', K.WASTE)
    g.react(key, caption, S.CLEANUP, ((precursor, R.TEMPLATE), (stock, R.CONDITION)),
            (selected, excluded), changes_molecule=False, source=source)
    g.mark_terminal(Terminal(excluded.id, Disposition.DISCARD,
                             'Composition and recovery by molecular class are unassigned.'))
    return selected


def protocol_graph():
    g=ProtocolGraph('epiGBS — source PstI adapter/nick-repair scope',authority=SOURCE,representation='published_instance')
    x=g.input('genomic','Plant genomic DNA for one sample; native methylation varies by site',K.MOLECULAR,primary=True)
    enzyme = g.input('psti', '40 U PstI (R0140S)', K.CATALYST)
    digest_conditions = g.input('digest_conditions', '400 ng gDNA in 40 µL 1× NEBuffer 3.1 with BSA, 37 °C for 17 h',
                                K.CONDITION, source=METHODS)
    fragments = g.product('digest_product', 'PstI digestion mixture with representative fragments',
                          K.MOLECULAR, state=psti_fragment())
    g.react('digest', 'Digest genomic DNA with PstI and expose cohesive 3′ ends',
            S.DIGESTION, ((x, R.TEMPLATE), (enzyme, R.CATALYST), (digest_conditions, R.CONDITION)), (fragments,),
            source=METHODS)
    a=g.input('adapter_a','FigS1 methylated unphosphorylated A adapter; selected A1 inventory example',K.OLIGO,state=adapter('A'),chemical_state=MethylatedAdapterInventory('A'))
    b=g.input('adapter_b','FigS1 methylated unphosphorylated B adapter; selected B1 inventory example',K.OLIGO,state=adapter('B'),chemical_state=MethylatedAdapterInventory('B'))
    lig=g.input('ligation_reagent','4,000 U T4 DNA ligase (M0202) in 1× T4 DNA ligase buffer',K.CATALYST)
    lig_conditions=g.input('ligation_conditions','1,200 pg of each adaptor with 40 µL digest in 60 µL; 22 °C for 3 h, then 4 °C overnight, no inactivation',K.CONDITION,source=METHODS)
    y=g.product('nicked','Source nicked precursor cohort: AA/AB/BA/BB, free adapters, genomic material and other reaction companions',K.MOLECULAR,state=nick_translation_contact(),chemical_state=classes())
    a_end, = a.state.overhangs
    b_end, = b.state.overhangs
    genomic_end, opposite_end = fragments.state.overhangs
    geometry=AdapterLigationGeometry.known(
        'cohesive', a.state, b.state, fragments.state,
        contact_pairs=((a_end, genomic_end), (b_end, opposite_end)),
        statement='The representative A/B class has two 3′ TGCA contacts on opposite '
                  'ends of one PstI fragment. Supplementary Fig. S3 allows either adapter '
                  'at either end, so the reaction also retains the alternative classes. '
                  'Their 5′ hydroxyls leave unsealed nicks on the adapter strands.')
    g.react('ligate','Ligate the barcoded adapters; each unphosphorylated adapter 5′ end leaves a nick',S.LIGATION,((fragments,R.TEMPLATE),(a,R.STRUCTURAL),(b,R.STRUCTURAL),(lig,R.CATALYST),(lig_conditions,R.CONDITION)),(y,),geometry=geometry,source=METHODS)
    contribution = g.product('pool_contribution', 'Aliquot of the individual ligation', K.MOLECULAR)
    remainder = g.product('ligation_remainder', 'Untransferred individual ligation', K.MOLECULAR)
    g.react('select_for_pool', 'Take a subsample of the individual ligation', S.SPLIT,
            ((y, R.TEMPLATE),), (contribution, remainder),
            changes_molecule=False, source=LAB_PROTOCOL)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                             'Fate of the untransferred material is unassigned.'))
    others = g.input('other_ligations', 'Subsamples from the other ligations in the species pool',
                     K.MOLECULAR)
    pool = g.product('species_pool', 'Pooled ligations from the same species', K.MOLECULAR)
    g.react('pool_species', 'Combine ligation aliquots within species', S.POOL,
            ((contribution, R.TEMPLATE), (others, R.TEMPLATE)), (pool,),
            changes_molecule=False, source=LAB_PROTOCOL)
    reduced = native_cleanup(g, 'reduce_volume', pool, 'Concentrate the species pool',
                             'QIAquick PCR cleanup (28104) to 60 µL', 'Concentrated species pool', source=METHODS)
    selected = native_cleanup(g, 'size_select', reduced, 'Size-select the ligation products',
                              '0.8× AMPure XP favoring fragments above 200 bp; 24 µL eluate',
                              'Recovered size-selected ligation pool', state=nick_translation_contact(),
                              source=METHODS)
    nick_source = 'Published epiGBS Supplementary Figure 9, panels a–c'
    pol = g.input('pol_i', '7.5 U DNA polymerase I (M0209S)', K.CATALYST,
                  source=nick_source)
    nick_conditions = g.input('nick_conditions', '18 µL library in 25 µL 1× NEBuffer 2, 15 °C for 1 h',
                              K.CONDITION, source=METHODS)
    nucleotides = g.input('nick_translation_nucleotides',
                          '2.5 µL 10 mM 5-methylcytosine dNTP mix (Zymo D1030)',
                          K.MOLECULAR, source=nick_source)
    z=g.product('repaired','Source selected nick-translated adapter classes plus unrepaired/partial DNA, released nucleotides and enzymes; no perfect repair or cleanup assumed',K.MOLECULAR,state=nick_translation_contact(repaired=True),
                chemical_state=tuple(c.nick_translate_selected() for c in classes()))
    g.react('nick_translate', 'Replace the adapter-side bases from the nick',
            S.EXTENSION, ((selected, R.TEMPLATE), (pol, R.CATALYST),
                          (nucleotides, R.NUCLEOTIDES), (nick_conditions, R.CONDITION)), (z,),
            source=nick_source + '; ' + METHODS)
    g.declare_reviewed_scope((pol.id, nucleotides.id, nick_conditions.id, 'nick_translate'), nick_source)
    conversion_aliquot = g.product('conversion_aliquot', 'Nick-translated pool aliquot for bisulfite',
                                  K.MOLECULAR, state=z.state)
    reserve = g.product('repair_remainder', 'Untransferred nick-translated pool', K.MOLECULAR)
    g.react('reserve_for_conversion', 'Allocate part of the nick-translated pool for bisulfite',
            S.SPLIT, ((z, R.TEMPLATE),), (conversion_aliquot, reserve),
            changes_molecule=False, source=LAB_PROTOCOL)
    g.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED,
                             'The detailed protocol also describes optional pre-conversion PCR QC. '
                             'No fate is assigned to this remainder on the main route.'))
    bisulfite = g.input('bisulfite_condition', 'EZ DNA Methylation-Lightning kit with 20 µL library: 98 °C for 8 min, '
                        '54 °C for 1 h, then up to 20 h at 4 °C', K.CONDITION)
    converted = g.product('bisulfite_product', 'Bisulfite-treated fragments before desulfonation and reaction companions',
                          K.MOLECULAR)
    g.react('bisulfite', 'Convert the nick-translated library with bisulfite', S.CHEMICAL_CONVERSION,
            ((conversion_aliquot, R.TEMPLATE), (bisulfite, R.CONDITION)), (converted,),
            source=METHODS)
    kit_guide = 'Zymo EZ DNA Methylation-Lightning instructions, pp. 4–5; study revision open'
    bound = native_cleanup(
        g, 'conversion_column', converted, 'INFERRED — bind treated DNA and wash the column',
        'Zymo-Spin IC column, binding buffer and initial wash', 'Column-bound treated DNA',
        source=kit_guide, inferred=True)
    desulfonation_buffer = g.input('desulfonation_buffer', 'L-Desulphonation Buffer',
                                   K.CONDITION, inferred=True)
    desulfonated = g.product('desulfonated', 'Column-bound desulfonated DNA', K.MOLECULAR,
                             inferred=True)
    g.react('desulfonate', 'INFERRED — complete conversion on the column',
            S.CHEMICAL_CONVERSION, ((bound, R.TEMPLATE), (desulfonation_buffer, R.CONDITION)),
            (desulfonated,), source=kit_guide)
    x = native_cleanup(
        g, 'pre_pcr_workup', desulfonated, 'INFERRED — wash and elute converted single-stranded DNA',
        'Post-desulfonation washes and elution', 'Recovered preparation with conditional A/B strand',
        state=selected_pcr_template(), source=kit_guide, inferred=True)
    first = first_pcr_contact(x.state)
    second = PrimerExtension(
        first.product('Conditional complete PE-PCR 2 daughter'),
        Construct([Segment('PE-PCR 1', il.NEBNEXT_UNIVERSAL_PRIMER)]),
        len(first.template.segments[0]),
        'A complete copy of the selected A arm provides the 3′ contact for PE-PCR 1.',
    )
    for extension, title in (
        (first, 'PE-PCR 2 on the recovered B arm'),
        (second, 'PE-PCR 1 after copying the A arm'),
    ):
        g.annotate(DetailView(x.id, 'INFERRED — ' + title, extension.statement,
                              state=extension.rows()))
    copied = second.product('Conditional amplified A/B strand')
    amplified_state = Scene.duplex(
        [replace(segment, inferred=True, top='XXX...XXX', bottom=None)
         if segment.is_role_token() else replace(segment, inferred=True) for segment in copied],
        label='INFERRED — one A/B daughter duplex',
    )
    primers=[]
    for key,body in [('primer1',il.NEBNEXT_UNIVERSAL_PRIMER),('primer2',il.PE_PCR_PRIMER_2)]:
        primers.append(g.input(key,('Illumina PE PCR Primer 1.0' if key=='primer1' else 'Illumina PE PCR Primer 2.0')+' (Supplementary Fig. 1b)',K.OLIGO,state=Construct([Segment('source PCR primer',body)])))
    aliquots = tuple(g.product(f'pcr_aliquot_{number}', f'1 µL converted DNA for PCR tube {number}',
                               K.MOLECULAR, state=x.state)
                     for number in range(1, 5))
    remainder = g.product('untransferred_converted_dna', 'Unassigned remainder of the converted eluate',
                          K.MOLECULAR, state=x.state)
    g.react('allocate_replicate_pcr', 'Allocate four aliquots from the same converted species pool',
            S.SPLIT, ((x, R.TEMPLATE),), (*aliquots, remainder),
            changes_molecule=False, source=LAB_PROTOCOL)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                             'The companion protocol does not assign remaining eluate to the final library.'))
    g.declare_reviewed_scope(('allocate_replicate_pcr',), LAB_PROTOCOL + ', step 15')
    products = []
    geometry = PCRGeometry.unavailable(
        x.state,
        reason='On the conditionally reconstructed converted A-to-B strand, the printed PE-PCR 2 order '
        'pairs to the retained B-side arm. The PE-PCR 1 reference uses its daughter. '
        'The native recovered population and complete products remain unresolved.')
    for number, aliquot in enumerate(aliquots, 1):
        key = 'pcr' if number == 1 else f'pcr_{number}'
        ready_mix = g.input(key + '_reagent', f'5 µL KAPA HiFi HotStart Uracil+ ReadyMix with 3 pmol of each primer, 10 µL, 18 cycles (tube {number})',
                            K.MOLECULAR, source=LAB_PROTOCOL)
        enzyme = g.product(key + '_polymerase', 'Polymerase from that aliquot', K.CATALYST)
        dntps = g.product(key + '_dntps', 'dNTPs from that aliquot', K.MOLECULAR)
        buffer = g.product(key + '_buffer', 'Buffer from that aliquot', K.CONDITION)
        g.react(key + '_ready_mix', 'Identify the co-present ReadyMix contributions', S.GENERIC,
                ((ready_mix, R.TEMPLATE),), (enzyme, dntps, buffer),
                source=LAB_PROTOCOL + '; KAPA HiFi HotStart Uracil+ ReadyMix technical data sheet, p. 2',
                changes_molecule=False)
        amplified = g.product('amplified' if number == 1 else f'amplified_{number}',
                              f'PCR descendants and reaction companions in tube {number}', K.MOLECULAR,
                              state=amplified_state, inferred=True)
        g.react(key, f'Amplify converted DNA in species PCR tube {number}', S.PCR,
                ((aliquot, R.TEMPLATE), *((primer, R.STRUCTURAL) for primer in primers),
                 (enzyme, R.CATALYST), (dntps, R.STRUCTURAL), (buffer, R.CONDITION)),
                (amplified,), geometry=geometry, source=LAB_PROTOCOL)
        products.append(amplified)
        g.declare_reviewed_scope((ready_mix.id, key + '_ready_mix', key), LAB_PROTOCOL + ', step 15')
    amplified_pool = g.product('replicate_pcr_pool', 'Per-species pool of PCR products', K.MOLECULAR,
                               state=amplified_state, inferred=True)
    g.react('pool_replicate_pcr', 'Pool the four per-species PCR products', S.POOL,
            tuple((product, R.TEMPLATE) for product in products), (amplified_pool,), source=LAB_PROTOCOL)
    concentration = g.product('qubit_fraction', 'Post-PCR aliquot for Qubit dsDNA HS', K.MOLECULAR)
    size_sample = g.product('bioanalyzer_fraction', 'Post-PCR aliquot for Bioanalyzer', K.MOLECULAR)
    reserve = g.product('species_library', 'Retained species library for the sequencing pool',
                         K.LIBRARY, state=amplified_pool.state, inferred=True)
    g.react('allocate_library_qc', 'Take separate concentration and library size samples', S.SPLIT,
            ((amplified_pool, R.TEMPLATE),), (reserve, concentration, size_sample),
            changes_molecule=False, source=LAB_PROTOCOL)
    outcomes = []
    for key, sample, method, label in (
        ('qubit', concentration, 'Qubit dsDNA HS assay', 'Measured species-library concentration'),
        ('bioanalyzer', size_sample, 'Bioanalyzer High Sensitivity DNA chip', 'Size and dimer assessment'),
    ):
        assay = g.input(key + '_assay', method, K.CONDITION, source=LAB_PROTOCOL)
        result = g.product(key + '_result', label, K.CONDITION)
        g.react(key + '_measure', 'Measure ' + label.lower(), S.GENERIC,
                ((sample, R.ANALYTE), (assay, R.CONDITION)), (result,),
                changes_molecule=False, source=LAB_PROTOCOL)
        outcomes.append((result, R.CONDITION))
    other_libraries = g.input('other_libraries', 'Other qualified species libraries', K.LIBRARY,
                              source=LAB_PROTOCOL)
    sequencing_pool = g.product('sequencing_pool', 'Final pooled epiGBS libraries', K.LIBRARY,
                               state=reserve.state, inferred=True)
    g.react('pool_sequencing_libraries', 'Combine qualified species pools for final sequencing',
            S.POOL, ((reserve, R.TEMPLATE), (other_libraries, R.TEMPLATE), *outcomes),
            (sequencing_pool,), source=LAB_PROTOCOL)
    g.declare_reviewed_scope(
        ('pool_replicate_pcr', 'allocate_library_qc', 'qubit_assay', 'qubit_measure',
         'bioanalyzer_assay', 'bioanalyzer_measure', 'other_libraries',
         'pool_sequencing_libraries', sequencing_pool.id),
        LAB_PROTOCOL + ', steps 15–20; optional nano-run feedback outside this graph',
    )
    run_source = LAB_PROTOCOL + ', step 20 and Equipment'
    sequencer = g.input('hiseq_2500', 'Illumina HiSeq 2500 for paired-end acquisition',
                         K.CONDITION, source=run_source)
    submitted = g.product('sequencing_submission', 'Pooled plant libraries submitted for acquisition',
                          K.LIBRARY, state=sequencing_pool.state)
    g.react('submit_pool', 'Submit the final pooled epiGBS libraries to HiSeq',
            S.GENERIC, ((sequencing_pool, R.TEMPLATE), (sequencer, R.CONDITION)), (submitted,),
            changes_molecule=False, source=run_source)
    g.annotate(SourceDiscrepancy(
        'submit_pool', 'HiSeq mode and reagent assignment',
        (SourceClaim('Published epiGBS Online Methods, EpiGBS PCR paragraph',
                     'rapid run-mode paired-end sequencing on HiSeq2500 using HiSeq v4 reagents'),
         SourceClaim('Wagemaker et al., companion lab protocol, Equipment and step 20',
                     'HiSeq 2500 in Rapid Run mode with HiSeq v4 reagents'),
         SourceClaim('Illumina HiSeq 2500 System Guide 15035786 v03, revision history and mode workflows',
                     'HiSeq v4 is a High Output mode; Rapid Run uses its own chemistry')),
        'Use the shared instrument and paired-end assignment. Leave the run mode and reagent kit open.',
        'The two names given together in the published Methods and the companion protocol describe different manufacturer configurations.',
        'The wording does not identify which configuration was used on this study run.',
    ))
    g.declare_reviewed_scope((sequencer.id, 'submit_pool', submitted.id), run_source)
    import seqprimers as sp
    library = Construct(submitted.state.strands['top'].segs, name='INFERRED epiGBS A/B library')
    read_primers = (sp.TRUSEQ['R1'],
                    sp.custom('Read 2', 'PE Read 2 Sequencing Primer', il.PE_READ2_PRIMER,
                              'Illumina Adapter Sequences #1000000002694, obsolete PE oligos; '
                              'installed by the printed PE PCR Primer 2.0'))
    g.sequence(submitted, SequencingPlan(
        library=library, primers=read_primers,
        acquired_roles=('Read 1', 'Read 2'),
        read_uses={'Read 1': 'extract_then_include', 'Read 2': 'extract_then_include'},
        limitation='The published Methods and companion specify paired-end HiSeq 2500. Their Rapid Run and HiSeq v4 '
                   'wording conflicts with the manufacturer’s mode assignments. Actual mode, chemistry, '
                   'read cycles and native sequencing primer occupancy remain open. '
                   'The combined PRJNA287755 deposit confirms HiSeq 2500. Its raw R1 and R2 '
                   'records each have a fixed 125-base primary field and a second one-base field. '
                   'The official RunInfo lists both raw entries and both split entries under the '
                   'same Daphnia sample label. This combined-pool record cannot assign plant-specific '
                   'cycles or the extra field’s role.'))
    g.add_source_item(SourceItem('pending','Defining published full Methods and native molecular contacts',
                                 'The inspected Elshire 2011 Figure 1a and Methods establish the predecessor '
                                 'common-arm architecture. Child B barcode, PstI ends, methylation and nick repair '
                                 'follow the local originals. The full defining preparation and native primer contacts remain open.'))
    g.cover_source_item(SourceCoverage(
        'pending', 'modelled', 'pcr',
        'Published Online Methods read 2026-12-20: PstI digestion, adaptor ligation, QIAquick/0.8× AMPure, '
        'nick translation with 5mC dNTPs and Pol I, EZ Lightning bisulfite, four 18-cycle KAPA Uracil+ '
        'PCRs with the Supplementary Fig. 1b PE primers, HiSeq 2500 paired-end. PE PCR Primer 2.0 pairs on '
        'the B arm of the converted strand and PE PCR Primer 1.0 on its copy (computed contacts).'))
    g.declare_reviewed_scope((
        'genomic', 'psti', 'digest_conditions', 'digest', 'adapter_a', 'adapter_b', 'ligation_reagent',
        'ligation_conditions', 'ligate', 'select_for_pool', 'other_ligations', 'pool_species',
        'reduce_volume', 'reduce_volume_condition', 'size_select', 'size_select_condition',
        'reserve_for_conversion', 'bisulfite', 'bisulfite_condition', 'primer1', 'primer2'), METHODS)
    g.declare_reviewed_scope((
        'conversion_column', 'conversion_column_condition', 'desulfonate', 'desulfonation_buffer',
        'pre_pcr_workup', 'pre_pcr_workup_condition'),
        'Zymo EZ DNA Methylation-Lightning instructions, pp. 4–5 ("all according to the manufacturer’s protocol")')
    return g

PAGE_FILE = 'epigbs.html'


def render_page():
    from chemdraw import protocol_graph_panels
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, SourceRead, assemble_page

    graph = protocol_graph().require_publishable()
    plan = graph.sequencing['sequencing_submission']
    title = 'epiGBS — reference-free bisulfite genotyping by sequencing'
    readout = SequencingReadout(
        'sequencing_submission',
        caption='INFERRED — amplified A/B library with PE Read 1 and Read 2 sites',
        note='The drawn molecule is one PstI fragment with adapter A on one end and B on the other; '
             'AA, BB and the reverse orientation also occur. The A1/B1 barcodes are inventory examples. '
             'Adapter and PCR primer orders are printed in Supplementary Fig. 1; the sequencing primers '
             'are the standard PE primers whose sites those PCR primers install. Read cycles are not reported.',
        reads=(
            SourceRead('Read 1', None, 'A barcode (4–6 bases), the PstI site, then converted sequence from one '
                       'fragment end. The barcode is stripped during demultiplexing.', 'extract_then_include'),
            SourceRead('Read 2', None, 'B barcode (4 bases), the PstI site, then converted sequence from the '
                       'opposite end. A converted and an unconverted recognition site in the pair assign '
                       'Watson or Crick.', 'extract_then_include'),
        ),
    )
    return assemble_page(graph, (
        head(title),
        '<main class="wrap" data-protocol-complete="true">'
        f'<h1>{title}</h1>',
        info('<a href="https://doi.org/10.1038/nmeth.3763">van Gurp et al. (2016)</a>. PstI fragments '
             'receive barcoded, fully methylated, unphosphorylated adapters. Nick translation with '
             '5-methyl-dCTP seals the adapter strands so they survive bisulfite conversion, and PCR '
             'with the PE primers yields paired reads from both fragment ends.'),
        '<p class="research-notes"><a href="01_epigbs.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        AnnotationSlot.INTRO,
        '<h2>From PstI fragment to sequencing library</h2>',
        AnnotationSlot.BEFORE_WORKFLOW,
        protocol_graph_panels(graph, collapse_precursors=True),
        readout,
        '<details><summary>Primer contacts, run configuration and source records</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        AnnotationSlot.SEQUENCING,
        info('Source: ' + SOURCE + '.'),
        '</details></main>',
    ), collapse_detail_views=True)


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();old=SelectedAdapterRepair(('A','B'),((2,'native5mC'),));new=old.nick_translate_selected()
    c('repair does not rewrite native genomic methylation',new.genomic_methylation,old.genomic_methylation)
    c('precursor persists separately from selected descendant',(old.repaired,new.repaired),(False,True))
    c('all ordered adapter classes retained',{x.ends for x in classes()},{('A','A'),('A','B'),('B','A'),('B','B')})
    c.raises('invalid adapter identity rejected',lambda:SelectedAdapterRepair(('A','C')))
    c.raises('already repaired class cannot masquerade as precursor',new.nick_translate_selected)
    for k in ('A','B'):adapter(k) # Scene validates both barcode and fixed-body pairing.
    g=protocol_graph()
    c('repair precedes conversion',g.steps['reserve_for_conversion'].inputs[0].material,'repaired')
    c('post-conversion eluate supplies the four PCR aliquots',
      g.steps['allocate_replicate_pcr'].inputs[0].material,'pre_pcr_workup_product')
    c('All four reaction products feed the species pool',
      tuple(g.producer_of(port.material).id for port in g.steps['pool_replicate_pcr'].inputs),
      ('pcr', 'pcr_2', 'pcr_3', 'pcr_4'))
    c('graph is publishable after the published Methods review',g.publication_problems(),[])
    src=Source(sources_root()/'epigbs__10.1038+nmeth.3763'/'nmeth.3763_41592_2016_BFnmeth3763_MOESM158_ESM.pdf.txt','PublishedSI FigS9p11 original rendered; source chemical operation, not absence evidence')
    if have(c,src,label='published SI'):
        t=src.path.read_text();c('source explicitly distinguishes nick repair from bisulfite',all(x in t for x in ['non-phosphorylated adapters','DNA polymerase I','bisulfite']),True)
    workbook = Source(src.path.with_name(
        'nmeth.3763_41592_2016_BFnmeth3763_MOESM161_ESM.xlsx.txt'),
        'Published Fig. S1d workbook rows 10–13')
    if have(c, workbook, label='original Fig. S1d oligo rows'):
        rows = [line.split('\t') for line in workbook.path.read_text().splitlines()[9:13]]
        c('Workbook common adapter is the unbarcoded backbone', rows[0][2:],
          [revcomp(COMMON), COMMON + 'TGCA'])
        c('Workbook PCR primer orders', [rows[1][2], rows[2][2]],
          [il.NEBNEXT_UNIVERSAL_PRIMER, il.PE_PCR_PRIMER_2])
        c('Workbook A1 order', rows[3][2:],
          [
              ''.join(seg.top for seg in strand.segs) for strand in adapter('A').strands.values()
          ])
    c.report()

if __name__=='__main__':selftest()
