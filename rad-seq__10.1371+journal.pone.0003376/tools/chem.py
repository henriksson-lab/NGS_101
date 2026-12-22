"""Original RAD-seq source-owned components and operational graph."""
from copy import deepcopy
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
import illumina as il
from chemdraw import Scene, Segment, Construct, MolecularState, Workflow, revcomp, feature, panel, workflow_from_protocol_graph, workflow_panel
from protocol_graph import AnnotationSlot, ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SequencingPlan, SourceItem, SourceCoverage, Terminal, Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from page import head, info
from protocol_views import render_annotations
import seqprimers as sp

PAGE_FILE = 'rad-seq.html'
SOURCE = 'Baird et al.2008 DOI10.1371/journal.pone.0003376;published PMC2557064 Results72/Fig1 and Methods141/145.'
RUN_ARCHIVE = 'SRA001825.1'
QUICK_BLUNTING_GUIDE = 'https://www.neb.com/en-us/products/e1201-quick-blunting-kit'
RETAINED_AFTER_BARCODE = 26
GENOMIC_PRIMER_REFERENCE = sp.custom(
    'Read 1', 'Genome Analyzer genomic DNA sequencing primer', il.TRUSEQ_READ1,
    'Illumina Sequence Information for Customers, December 2008, p. 1',
)
P1_HEAD = il.NEBNEXT_UNIVERSAL_PRIMER
P2_A = 'CTCAGGCATCACTCGATTCCTCCGAGAACAA'
P2_B = il.P7[:21] + 'CGGAGGAATCGAGTGATGCCTGAGT'
FORWARD = il.P5[:20]
REVERSE = il.P7[:21]
READOUT_REVIEW = (
    'Reviewed 2026-12-20: published PMC2557064 Methods line 141 (RAD library preparation and '
    'sequencing), Results line 72 / Figure 1 and Discussion line 127; the cited Y-adapter '
    'predecessor (Coyne et al. 2004, PMC520878) and the December 2008 Illumina sequence '
    'information sheet were read in earlier rounds. The Methods state only that "Illumina Solexa '
    'protocols were followed for sequencing" on a Genome Analyzer; under the 2026-12-20 '
    'standard-chemistry rule the period genomic Read 1 primer is drawn as inferred without an '
    'exact historical protocol revision. The cited archive submission SRA001825.1 does not '
    'resolve in current NCBI SRA (esearch: no items) or ENA (browser API 404; no stickleback '
    'read runs public before 2010), so no matched run configuration could be checked. The '
    'acquired cycle count and run assignment are unassigned study values shown as open on the '
    'page; the barcode-plus-26-base trim is presented only as downstream processing.')
INDEX = feature('rad.sample', 'sample_index', 'unknown', note='Source designed4/5nt sample barcode;member not assigned,not a random UMI.')
SOURCE_OLIGO_EXCEPTIONS = {'p1': 'Published PMC2557064 Methods141 prints lowercase xxxx for the SbfI4nt barcode (and xxxxx for EcoRI5nt); complete flanking oligos and5prime phosphate read in the original. Model imports exact canonical58nt body and its computed reverse complement, retaining the source barcode width as a structured unassigned sample index. Existing strict text matcher does not join lowercase x runs; no sequence-absence claim or synthetic source twin. Independent reviewer compared all four original P1 strands and the P2/PCR oligos to model components;whole-source transcription matches. Not an absence audit.'}


def p1_scene(enzyme='SbfI'):
    if enzyme not in {'SbfI', 'EcoRI'}:
        raise ValueError('Only the two source adapter variants are declared')
    width = 4 if enzyme == 'SbfI' else 5
    index = lambda: Segment('sample barcode', 'N' * width, placeholder=True, feature=INDEX)
    top = [Segment('source P1 body', P1_HEAD), index()]
    bottom = [index(), Segment('P1 complementary body', revcomp(P1_HEAD))]
    if enzyme == 'SbfI': top.append(Segment('source3prime cohesive end', 'TGCA'))
    else: bottom.insert(0, Segment('source5prime cohesive end', 'AATT'))
    sc = Scene(); sc.strand('top', top, label=enzyme+' P1 top')
    sc.anneal('bottom', bottom, to='top', pair=('P1 complementary body','source P1 body'), mod5='P', label='Source phosphorylated bottom')
    strand,end,polarity=('top','source3prime cohesive end','3-prime') if enzyme=='SbfI' else ('bottom','source5prime cohesive end','5-prime')
    sc.ligation_end(strand,end,kind='cohesive',polarity=polarity,owner='adapter')
    return sc


def p1_genomic_end(*, joined=False):
    # SbfI cuts CCTGCA|GG on the displayed strand. The selected right-hand
    # fragment retains the complementary 3′ TGCA end on the opposite strand.
    top = [Segment('retained SbfI half site', 'GG'),
           Segment('genomic interior', 'X' * 24, placeholder=True)]
    bottom = [Segment('opposite genomic interior', 'x' * 24, placeholder=True),
              Segment('opposite SbfI half site', revcomp(top[0].top)),
              Segment('genomic cohesive end', 'TGCA')]
    scene = Scene()
    if joined:
        adapter = p1_scene()
        top = list(adapter.strands['top'].segs) + top
        bottom += list(adapter.strands['bottom'].segs)
    scene.strand('top', top, mod5='' if joined else 'P')
    scene.anneal('bottom', bottom, to='top',
                 pair=('opposite SbfI half site', 'retained SbfI half site'))
    if joined:
        scene.junction('top', 'source3prime cohesive end', 'retained SbfI half site')
        scene.junction('bottom', 'genomic cohesive end', 'sample barcode')
    else:
        scene.overhang('bottom', 'genomic cohesive end', polarity='3-prime', owner='substrate')
    return scene


def p2_ordering():
    # Separate source ordering strands, not a falsely paired full Y structure.
    sc = Scene()
    sc.strand('a', [Segment('source P2 top', P2_A)], mod5='P', label='P2 top5prime phosphorylated')
    sc.strand('b', [Segment('source P2 bottom body', P2_B[:-1]),Segment('terminal3prime T',P2_B[-1])], label='P2 bottom;source divergent arm')
    sc.ligation_end('b','terminal3prime T',kind='cohesive',polarity='3-prime',owner='adapter')
    return sc


P2_STEM_NT = 24


def p2_binding_reference():
    sc = Scene()
    sc.strand('a', [Segment('P2 top stem', P2_A[:P2_STEM_NT]),
                    Segment('P2 top fork arm', P2_A[P2_STEM_NT:])],
              mod5='P', label='P2 top')
    sc.anneal('b', [Segment('P2 bottom fork arm', P2_B[:-(P2_STEM_NT + 1)]),
                    Segment('P2 bottom stem', P2_B[-(P2_STEM_NT + 1):-1]),
                    Segment('terminal T', P2_B[-1])],
              to='a', pair=('P2 bottom stem', 'P2 top stem'),
              unpaired=('P2 top fork arm', 'P2 bottom fork arm'), label='P2 bottom')
    sc.ligation_end('b', 'terminal T', kind='cohesive', polarity='3-prime')
    return sc


def p2_joined_region():
    sc = Scene()
    sc.strand('top', [Segment('genomic fragment end', 'X' * 24, placeholder=True),
                      Segment('insert dA', 'A'), Segment('P2 top stem', P2_A[:P2_STEM_NT]),
                      Segment('P2 top fork arm', P2_A[P2_STEM_NT:])],
              label='INFERRED — P2 joined to the selected distal genomic end')
    sc.anneal('bottom', [Segment('P2 bottom fork arm', P2_B[:-(P2_STEM_NT + 1)]),
                         Segment('P2 bottom stem', P2_B[-(P2_STEM_NT + 1):-1]),
                         Segment('terminal T', P2_B[-1]),
                         Segment('genomic complement', 'x' * 24, placeholder=True)],
              to='top', pair=('terminal T', 'insert dA'),
              unpaired=('P2 top fork arm', 'P2 bottom fork arm'), label='opposite joined strand')
    sc.junction('top', 'insert dA', 'P2 top stem')
    sc.junction('bottom', 'terminal T', 'genomic complement')
    return sc


def p2_prepared_end():
    sc = Scene()
    sc.strand('insert', [Segment('genomic end', 'X' * 24, placeholder=True), Segment('insert dA', 'A')],
              label='representative distal sheared and A-tailed end')
    sc.anneal('complement', [Segment('genomic complement', 'x' * 24, placeholder=True)],
              to='insert', pair=('genomic complement','genomic end'), mod5='P')
    sc.overhang('insert','insert dA',polarity='3-prime',owner='substrate')
    return sc



def selected_pcr_copy(retained=None):
    # The P2-B 3′ end joins the genomic 5′ end opposite the distal dA.
    # A conditional full traversal connects the two retained regional views.
    if retained is None:
        p1_bottom = p1_genomic_end(joined=True).strands['bottom'].segs
        p2_bottom = p2_joined_region().strands['bottom'].segs
    else:
        p1_bottom = retained.strands['Retained P1 end'].segs
        p2_bottom = retained.strands['bottom'].segs
    p2_arm = tuple(part for part in p2_bottom if part.name != 'genomic complement')
    original = Construct([*p2_arm, *p1_bottom],
                         name='Conditional P2-B–insert–P1 original strand')
    primer = Construct([Segment('Source P1-forward primer', FORWARD)])
    return PrimerExtension(original, primer, len(FORWARD),
                           'Inferred P1-forward copy across the selected SbfI insert into P2-B.')


def selective_pcr_reference(retained=None):
    first = selected_pcr_copy(retained)
    daughter = first.product('P1-initiated daughter')
    reverse = Construct([Segment('Source P2-reverse primer', REVERSE)])
    second = PrimerExtension(daughter, reverse, len(REVERSE),
                            'The reverse primer contacts the copied P2-B arm on the daughter.')
    return first, second

def protocol_graph():
    g = ProtocolGraph('RAD-seq — original SbfI library route', authority=SOURCE, representation='published_instance')
    def op(key,label,kind,material,reagent_label,*,drawing=None):
        is_condition=kind in {S.THERMAL_TREATMENT,S.FRAGMENTATION}
        reagent=g.input(key+'_reagent',reagent_label,K.CONDITION if is_condition else K.CATALYST)
        product=g.product(key+'_mixture',label+';original and newly generated material/reaction remnants not quantitatively resolved',K.MOLECULAR,state=drawing)
        g.react(key,label,kind,((material,R.TEMPLATE),(reagent,R.CONDITION if is_condition else R.CATALYST)),(product,));return product
    def cleanup(key,material,label,*, drawing=None):
        procedure=g.input(key+'_procedure',label,K.SELECTION)
        keep=g.product(key,'Source recovered preparation;purity/recovery unquantified',K.MOLECULAR,state=drawing)
        reject=g.product(key+'_reject','Physically excluded fractions;composition unassigned',K.WASTE)
        g.react(key+'_step',label,S.CLEANUP,((material,R.TEMPLATE),(procedure,R.SELECTION)),(keep,reject))
        g.discard(reject,'Source actual physical separation,not perfect depletion.');return keep
    def with_retained_p1(scene, source, strand='Retained P1 end'):
        p1_interval = Construct(source.strands[strand].segs,
                                name='P1-bearing strand retained in the selected class')
        scene.strand('Retained P1 end', p1_interval.segments, label=p1_interval.name)
        scene.note('Retained P1 end', 'Separate view of the retained P1-bearing end. '
                   'The distance to the distal end is unassigned.')
        return scene

    def ligate(key,material,adapter,label):
        published=key=='p1_ligate'
        enzyme=g.input(key+'_ligase','Actual source1000U T4DNA ligase' if published else 'INFERRED — functional ligase for reported P2 joining; actual identity/dose unreviewed',K.CATALYST,inferred=not published)
        additions=()
        if published:
            atp=g.input('p1_atp','Actual source1ul100mM rATP contribution',K.MOLECULAR)
            buffer=g.input('p1_supplement','Actual1ul10xEcoRIbuffer and5ulwater; separate source supply allocations, packagingunassigned',K.MOLECULAR)
            additions=((atp,R.STRUCTURAL),(buffer,R.STRUCTURAL))
        selected = (p1_genomic_end(joined=True) if published
                    else with_retained_p1(p2_joined_region(), material.state))
        product=g.product(key+'_mixture','Selected ligated DNA and possible companion material',K.MOLECULAR,
                          state=selected, inferred=True)
        geometry=AdapterLigationGeometry.known(
            'cohesive', adapter.state,
            material.state,
            contact_pairs=((adapter.state.overhangs[0], material.state.overhangs[0]),),
            statement='The source P1 and representative SbfI substrate carry opposing 3′ TGCA ends.' if published else
                      'Both P2 oligos pair over a 24-base stem. Its 3′ T pairs with the genomic 3′ dA.')
        g.react(key,'INFERRED — representative SbfI end and P1 junction. '+label if published else 'INFERRED — join the P2 Y adapter to the dA-tailed end',S.LIGATION,((material,R.TEMPLATE),(adapter,R.STRUCTURAL),(enzyme,R.CATALYST))+additions,(product,),geometry=geometry);return product
    dna=g.input('dna','Source threespine stickleback genomic DNA; selected SbfI route',K.MOLECULAR,primary=True)
    dna=op('digest','Source SbfI digest37°C15min;EcoRI is a separate source adapter branch',S.DIGESTION,dna,'Source SbfI;actual genomic fragment sequences not assigned',drawing=p1_genomic_end())
    dna=op('digest_inactivation','Heat-inactivate the restriction enzyme',S.THERMAL_TREATMENT,dna,'Source 65 °C, 20 min heat treatment; not physical enzyme removal',drawing=dna.state)
    p1=g.input('p1','Source SbfI P1 adapter,structured4nt sample index and phosphorylated bottom',K.ADAPTER,state=p1_scene())
    dna=ligate('p1_ligate',dna,p1,'Source P1 ligation before pooling and shearing')
    dna=op('ligation_inactivation','Heat-inactivate the ligase; free adapters and remnants persist',S.THERMAL_TREATMENT,dna,'Source 65 °C, 20 min heat treatment',drawing=dna.state)
    peer_state = Scene()
    peer_state.strand('other genomes', [
        Segment('Other sample DNA with independently attached P1 barcodes',
                '[independent P1-tagged DNA]', placeholder=True)
    ], label='Other barcoded DNA contributing to the pool')
    additional=g.input('other_samples','Other independently digested/barcoded P1-ligated samples; exact members unassigned',
                       K.MOLECULAR,state=peer_state,source=SOURCE)
    pool_view = deepcopy(dna.state)
    pool_view.strand('other genomes', peer_state.strands['other genomes'].segs,
                     label=peer_state.strands['other genomes'].label)
    pooled=g.product('pool','Source multiplexed preparations;sample identity remains in P1 barcode',
                     K.MOLECULAR,state=pool_view)
    g.react('sample_pool','Source physical pooling after P1 tagging',S.POOL,
            ((dna,R.TEMPLATE),(additional,R.TEMPLATE)),(pooled,),changes_molecule=False,source=SOURCE)
    sheared_view = deepcopy(dna.state)
    sheared_view.strand('other fragments', [
        Segment('Fragments from the same pool, with or without a retained P1 end',
                '[other genomic fragments]', placeholder=True)
    ], label='Separate fragment populations after pooled random shearing')
    dna=op('shear','Randomly sonicate the pool; fragments with and without P1',S.FRAGMENTATION,pooled,'Source Bioruptor or Branson sonicator to an average of 500 bp;cleavage positions/end chemistry unassembled',
           drawing=sheared_view)
    dna=cleanup('first_gel',dna,'Source1%agarose300–700bp excision/MinElute extraction',
                drawing=dna.state)
    blunt_mix = g.input('blunt_reagent', 'Source NEB Quick Blunting Kit enzyme preparation',
                        K.CATALYST)
    distal_end = Scene.duplex(
        [Segment('Genomic distal duplex', 'N' * 24, placeholder=True)],
        label='INFERRED — blunt distal end of a selected sheared fragment', mod5='P',
    )
    distal_end.note('top', 'The kit reference supports blunt DNA and a 5′ phosphate at the repaired end.')
    polished = g.product('blunt_mixture', 'End-polished mixture with a selected blunt distal duplex',
                         K.MOLECULAR, state=with_retained_p1(distal_end, dna.state, strand='bottom'), inferred=True)
    g.react('blunt', 'INFERRED — polish the sheared distal DNA end', S.END_REPAIR,
            ((dna, R.TEMPLATE), (blunt_mix, R.CATALYST)), (polished,),
            source=SOURCE + ' End-class reference: NEB E1201 Product Information.',
            reason='The defining Methods name Quick Blunting before Klenow tailing. The current '
                   'E1201 description supports the selected distal end; the historical kit lot '
                   'and original shearing endpoints remain unassigned.')
    dna=cleanup('blunt_cleanup',polished,'Source Quick Spin column',drawing=polished.state)
    adenine=g.input('adenine_supply','Source-written adenine(Fermentas) molecular contribution; exact nucleotide form/formulation unreviewed',K.MOLECULAR)
    klenow=g.input('a_tail_reagent','Source Klenow exo-minus, 15 U',K.CATALYST)
    tail_temperature=g.input('a_tail_temperature','Source 37°C incubation; duration unassigned',K.CONDITION)
    tailed=g.product('a_tail_mixture','Selected distal dA-tailed end and accompanying material',
                     K.MOLECULAR,state=with_retained_p1(p2_prepared_end(), dna.state),inferred=True)
    g.react('a_tail','INFERRED — add the distal dA before P2 ligation',S.TAILING,
            ((dna,R.TEMPLATE),(klenow,R.CATALYST),(adenine,R.STRUCTURAL),
             (tail_temperature,R.CONDITION)),(tailed,))
    dna=cleanup('tail_cleanup',tailed,'Source purification after adenylation; cartridge unassigned',
                drawing=tailed.state)
    p2=g.input('p2','Source divergent P2 strands with an inferred 24-base paired stem',
               K.ADAPTER,state=p2_binding_reference())
    dna=ligate('p2_ligate',dna,p2,'Source P2 ligation after random shearing/end polishing/A-tailing')
    dna=cleanup('p2_cleanup',dna,'Source purification and50µl elution',drawing=dna.state)
    aliquot=g.product('pcr_input','Source5µl aliquot for preparative PCR',K.MOLECULAR,state=dna.state)
    remainder=g.product('pcr_remainder','Independent remainder of source50µl elution;later fate unassigned',K.MOLECULAR)
    g.react('pcr_split','Source5µl PCR allocation with unallocated physical remainder',S.SPLIT,((dna,R.TEMPLATE),),(aliquot,remainder))
    g.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,'Source describes PCR aliquot;remaining preparation fate not assigned in model.'))
    primers=g.input('pcr_primer_mix','Actual source5ul10uM modifiedSolexa amplification-primer mix',K.MOLECULAR)
    f=g.product('forward','P1-forward20nt component of sameactualprimer mix',K.OLIGO,state=Construct([Segment('P1-forward',FORWARD)]))
    r=g.product('reverse','P2-reverse21nt component of sameactualprimer mix',K.OLIGO,state=Construct([Segment('P2-reverse',REVERSE)]))
    g.react('primer_components','Expose actual copresent PCR-primer mixture components; not extra doses',S.GENERIC,((primers,R.STRUCTURAL),),(f,r),changes_molecule=False)
    mix=g.input('pcr_mastermix','Actual source50ul Phusion Master Mix; exact historical formulation unreviewed',K.MOLECULAR)
    poly=g.product('phusion','Polymerase functional component of same actual master mix',K.CATALYST)
    nts=g.product('pcr_nts','Functional nucleotide component of same actual master mix; precise recipe unreviewed',K.MOLECULAR)
    other=g.product('pcr_other','Other copresent master-mix components; exact composition unassembled',K.MOLECULAR)
    g.react('pcr_components','Expose actual source master-mix components; no fresh independent doses',S.GENERIC,((mix,R.STRUCTURAL),),(poly,nts,other),changes_molecule=False)
    water=g.input('pcr_water','Actual source40ulwater added to PCR',K.MOLECULAR)
    program = g.input('pcr_program', '18 cycles following NEB Phusion product guidelines; exact profile open', K.CONDITION)
    first_copy, second_copy = selective_pcr_reference(aliquot.state)
    p1_contact = StrandPCRGeometry(
        aliquot.state, (PCRStrandContact('Retained P1 end', f.id, f.state, len(FORWARD)),),
        'The source P1-forward primer pairs to the retained P1 end. The complete link '
        'to the P2 side and the larger product population remain unassigned.')
    daughter = first_copy.product('Representative first RAD library strand')
    if second_copy.product().top().upper() != revcomp(daughter.top()).upper():
        raise ValueError('The selected P1/P2 copies must form a complementary RAD duplex')
    duplex = Scene.duplex(list(daughter), label='Conditional full traversal of P1 to P2')
    pcr_mixture = Scene.duplex(list(daughter), label='Conditional full traversal of P1 to P2')
    retained_p1 = aliquot.state.strands['Retained P1 end']
    pcr_mixture.strand('original P1-bearing interval', retained_p1.segs,
                       label='Original P1-bearing strand carried into the PCR mixture')
    copied=g.product('pcr','Selected RAD duplex within PCR products and accompanying material',
                     K.MOLECULAR,state=pcr_mixture,inferred=True)
    g.react('amplify','P1-initiated copying creates complementary P2 reverse-primer site before selective amplification;not guaranteed background elimination',S.PCR,((aliquot,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(poly,R.CATALYST),(nts,R.STRUCTURAL),(other,R.STRUCTURAL),(water,R.STRUCTURAL),(program,R.CONDITION)),(copied,),geometry=p1_contact)
    final_selector = g.input('final_gel_selector', 'Final preparative agarose size window', K.SELECTION,
                             source=SOURCE)
    final_slice = g.product('final_gel_slice', 'Excised 300–700 bp gel slice',
                            K.MOLECULAR, state=duplex, inferred=True)
    off_size = g.product('final_gel_excluded', 'Material outside the retained gel window', K.WASTE)
    g.react('final_excision', 'Excise the 300–700 bp region after preparative PCR', S.SELECTION,
            ((copied, R.TEMPLATE), (final_selector, R.SELECTION)), (final_slice, off_size),
            changes_molecule=False, source=SOURCE)
    g.discard(off_size, 'Outside the selected preparative gel fraction.')
    g.declare_reviewed_scope((final_selector.id, 'final_excision'), SOURCE + ' Methods, RAD library preparation')
    dna = cleanup('final_gel', final_slice, 'Recover DNA from the excised gel slice',
                  drawing=final_slice.state)
    dilution = g.input('final_dilution', 'Dilution to 10 nM; diluent and volume unassigned', K.CONDITION)
    lib = g.product('library', 'Diluted RAD library; representative amplified duplex',
                    K.LIBRARY, state=dna.state, inferred=True)
    g.react('dilute', 'Dilute recovered library before Solexa acquisition', S.GENERIC,
            ((dna, R.TEMPLATE), (dilution, R.CONDITION)), (lib,), changes_molecule=False)
    submitted = g.product('solexa_submitted', 'Diluted RAD preparation submitted for Solexa acquisition',
                          K.LIBRARY, state=lib.state, inferred=True)
    sequencer = g.input('solexa_instrument', 'Illumina Genome Analyzer (Solexa)',
                        K.CONDITION, source=SOURCE)
    g.react('submit_solexa', 'Submit the diluted RAD library for acquisition',
            S.GENERIC, ((lib, R.TEMPLATE), (sequencer, R.CONDITION)), (submitted,),
            changes_molecule=False, source=SOURCE)
    g.declare_reviewed_scope((sequencer.id, 'submit_solexa', submitted.id), SOURCE)
    g.sequence(submitted,SequencingPlan(
        library=daughter, acquired_roles=('Read 1',),
        read_uses={'Read 1': f'Identify the sample by its inline barcode and align the next '
                              f'{RETAINED_AFTER_BARCODE} retained bases. Exclude ambiguous reads.'},
        limitation='Source Illumina Genome Analyzer/Solexa protocols. The genomic primer '
                   'reference is compatible with the selected library. Exact acquired cycles '
                   'and run-level primer identity remain open. For stickleback, the authors trim to '
                   'the inline barcode plus 26 genomic bases, then remove reads with ambiguous bases. '
                   'Identical retained sequences are grouped by inline barcode and counted. '
                   'The Discussion proposes paired-end sequencing as a future application. '
                   'The defining Methods cite SRA submission ' + RUN_ARCHIVE + '.'))
    g.declare_reviewed_scope(('dna','digest_reagent','digest','digest_inactivation_reagent','digest_inactivation','p1','p1_atp','p1_supplement','p1_ligate_ligase','p1_ligate','ligation_inactivation_reagent','ligation_inactivation','other_samples','sample_pool','shear_reagent','shear','first_gel_procedure','first_gel_step','blunt_reagent','blunt','blunt_cleanup_procedure','blunt_cleanup_step','adenine_supply','a_tail_reagent','a_tail_temperature','a_tail','tail_cleanup_procedure','tail_cleanup_step','p2','p2_ligate','p2_cleanup_procedure','p2_cleanup_step','pcr_split','pcr_primer_mix','primer_components','pcr_mastermix','pcr_components','pcr_water','pcr_program','amplify','final_gel_procedure','final_gel_step','final_dilution','dilute','library'),SOURCE+' Methods line 141 supports the preparations and printed strands. Historical kit and run assignments remain open.')
    g.declare_reviewed_scope(('p2_ligate_ligase',),SOURCE+' Inferred functional ligase requirement for reported P2 joining; no historical enzyme identity/dose asserted.')
    g.add_source_item(SourceItem(
        'historical_readout', 'Native Solexa read configuration for the selected stickleback library',
        'Baird Methods already specify the library amplification reagents and cycling. The '
        'barcode-plus-26-base length is a downstream processing boundary. A run-level '
        'acquisition configuration or matched run assignment from legacy submission '
        'SRA001825.1 remains unverified.'))
    g.cover_source_item(SourceCoverage('historical_readout', 'excluded', reason=READOUT_REVIEW))
    return g


def render_page():
    graph = protocol_graph()
    first, second = selective_pcr_reference()
    daughter = graph.sequencing['solexa_submitted'].library
    read1 = sp.locate(daughter, GENOMIC_PRIMER_REFERENCE)
    barcode = next(s for s in daughter if s.feature == INDEX)
    barcode_spans = sp.feature_spans(daughter, (GENOMIC_PRIMER_REFERENCE,),
                                     {'Read 1': len(barcode.top) + RETAINED_AFTER_BARCODE})
    recipient_strand = p1_genomic_end().strands['top']
    read_boundary = next(seg.top for seg in recipient_strand.segs
                         if seg.name == 'retained SbfI half site')
    p1_overhang = next(seg.top for seg in p1_scene().strands['top'].segs
                       if seg.name == 'source3prime cohesive end')
    remnant = p1_overhang + read_boundary
    if (read1 is None or not read1.reads.startswith(barcode.top + remnant)
            or len(barcode_spans) != 1 or barcode_spans[0].cycle_start != 1):
        raise ValueError('The period genomic sequencing primer must read the barcode and SbfI remnant')
    plan = graph.sequencing['solexa_submitted']
    route = workflow_from_protocol_graph(
        graph, 'solexa_submitted', stop_steps={'digest'},
        omit_unchanged={'first_gel_step', 'blunt_cleanup_step', 'tail_cleanup_step',
                        'p2_cleanup_step', 'pcr_split', 'final_gel_step', 'dilute',
                        'submit_solexa'})
    return '\n'.join([
        head('RAD-seq'), '<main class="wrap" data-protocol-complete="true"><h1>RAD-seq</h1>',
        '<p>RAD-seq tags every SbfI cut site in a genome with a barcoded P1 adapter, pools the '
        'tagged samples, shears them randomly and adds a divergent P2 Y adapter to the sheared '
        'end. Only fragments carrying P1 can be amplified, so each read starts with the sample '
        'barcode and the SbfI remnant next to the restriction site. '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        '<p><a href="https://doi.org/10.1371/journal.pone.0003376">Baird et al., PLoS ONE (2008)</a>'
        ' · <a href="01_rad_seq.html">Research notes and source evidence</a></p>',
        info('The P1 and P2 adapters and PCR primers are printed in the Methods. The adapter '
             'joints and PCR contacts are inferred from those orders. Sequencing followed the '
             'standard Illumina Solexa protocols, so the period genomic Read 1 primer is drawn '
             'as inferred. The acquired cycle count and run assignment are not reported, and the '
             'cited archive submission ' + RUN_ARCHIVE + ' does not resolve in current SRA or ENA.'),
        '<h2>From the SbfI cut to the Solexa library</h2>',
        workflow_panel(route),
        '<details><summary>Full selected SbfI preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'solexa_submitted')), '</details>',
        '<details><summary>Ordering oligos and adapter reference</summary>',
        panel(p1_scene().rows(), caption='Source SbfI P1 adapter component'),
        panel(p2_ordering().rows(), caption='Separate P2 ordering strands'),
        panel(p2_binding_reference().rows(), caption='INFERRED — P2 Y adapter from both printed strands'),
        '</details>',
        '<details><summary>Founding PCR contacts and source references</summary>',
        panel(first.rows(), caption='INFERRED — P1-forward primer creates the first RAD library strand'),
        panel(second.rows(), caption='INFERRED — P2-reverse primer contacts the copied P2 arm'),
        info(f'<a href="{QUICK_BLUNTING_GUIDE}">NEB Quick Blunting kit reference</a>.'),
        info('Oligonucleotide sequences © 2006-2008 Illumina, Inc. All rights reserved.'),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        sp.diagram(daughter, (GENOMIC_PRIMER_REFERENCE,),
                   caption='INFERRED — period genomic Read 1 primer on the SbfI library'),
        sp.read_spec_table(
            (sp.read_spec('Read 1', None, f'Inline sample barcode at positions {barcode_spans[0].cycles}, '
                          f'then the SbfI remnant {remnant} and genomic sequence',
                          'extract_then_include'),),
            'The December 2008 Illumina genomic primer supports this inferred register. The study '
            'cites SRA submission ' + RUN_ARCHIVE + '. The loaded primer and acquired cycles are open.'),
        info(plan.read_uses['Read 1']),
        '<details><summary>Run and processing details</summary>', info(plan.limitation), '</details>',
        '</section>',
        '</main>',
    ])


def selftest():
    from checks import Check, Source, have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('P1 bottom phosphate retained',p1_scene().strands['bottom'].mod5,'P')
    c('Sample identifier is not UMI',p1_scene().strands['top'].segs[1].feature.role,'sample_index')
    c('Exact source P2 reverse primer is truncated canonical P7',P2_B.startswith(REVERSE),True)
    c('Random fragmentation follows physical sample pooling',g.steps['shear'].inputs[0].material,'pool')
    c('Preparative PCR uses source aliquot not remainder',g.steps['amplify'].inputs[0].material,'pcr_input')
    c('Physical PCR remainder has explicit unresolved fate',g.terminals['pcr_remainder'].disposition,Disposition.UNRESOLVED)
    c('Both PCR primers derive from same actual source mixture',tuple(g.producer_of(k).id for k in ('forward','reverse')),('primer_components','primer_components'))
    c('Publication gate accounts for every source item',g.publication_problems(),[])
    c('Finished page carries the completion marker','data-protocol-complete="true"' in render_page(),True)
    original=Source(sources_root() / 'rad-seq__10.1371+journal.pone.0003376' / 'journal.pone.0003376_PMC2557064.xml.txt','Published PMC2557064 Methods141;standard get_sources.py')
    if have(c,original,label='Whole source P1 transcription with lowercase barcode placeholders'):
        text=original.path.read_text()
        for enzyme in ('SbfI','EcoRI'):
            written=[]
            for strand in p1_scene(enzyme).strands.values():
                body=''.join(seg.top.replace('N','x') if seg.placeholder else seg.top for seg in strand.segs)
                written.append('5′-'+('Phos-' if strand.mod5=='P' else '')+body+'-3′')
            c('Whole printed '+enzyme+' P1 top/bottom and phosphate',tuple(value in text for value in written),(True,True))
        for key,label in (('forward','P1-forward primer'),('reverse','P2-reverse primer')):
            body=g.materials[key].state.top()
            c('Produced '+label+' matches original whole ordering',label+': 5′-'+body+'-3′' in text,True)
    c.report()
