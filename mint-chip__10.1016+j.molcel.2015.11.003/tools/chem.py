from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Row, Scene, Segment, Workflow, feature, panel,
                      revcomp, workflow_from_protocol_graph, workflow_panel)
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S,
                           SourceItem, SequencingPlan, DepositedReadLayout, Terminal, Disposition,
                           DetailView, AnnotationSlot, SourceCoverage)
from adapter_ligation import AdapterLigationGeometry
from endprep import blunt_duplex_scene
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from illumina import INDEX1_PRIMER, P5, P7, TRUSEQ_READ1, TRUSEQ_READ2
import seqprimers as sp
class B:
    def __init__(self,title,authority,start,kind=K.BIOLOGICAL):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',start,kind,primary=True)
    def stock(self,key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind,inputs=(),geometry=None,product='Source mixture including incomplete/unreacted/off-target classes; occupancy/recovery unassigned',reason=None,state=None):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state);kw={}
        if kind==S.MAGIC:kw['reason']=reason or 'Positive source operation; complete occupied molecular inputs/products and historical formulation unassembled, not a missing-information conclusion.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self,key,label,extra=(),*,state=None):
        y=self.g.product(key+'_kept','Actual source retained physical fraction; yield/carryover unassigned',K.MOLECULAR,state=state);w=self.g.product(key+'_waste','Actual separated source workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label))+tuple(extra),(y,w));self.g.discard(w,'Actual workup fraction excluded; no perfect specificity or molecular yield claim.');self.x=y
    def split(self,key,label,selected,remainder,disposition=Disposition.UNRESOLVED,*,state=None):
        y=self.g.product(key+'_selected',selected,K.MOLECULAR,state=self.x.state if state is None else state)
        remainder_kind = K.QC if disposition == Disposition.QC else K.MOLECULAR
        r=self.g.product(key+'_remainder',remainder,remainder_kind,state=self.x.state)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r));self.g.mark_terminal(Terminal(r.id,disposition,remainder));self.x=y;return y

AUTHORITY = ('Associated author manuscript PMC4707994 main 70–86 and 134–170; '
             'published Supplemental Information Table S2; Epicentre DNA End-Repair Kit ER81050.')
T7_ADAPTER_CORE = 'GAATTTAATACGACTCACTATAGGGTACACGACGCTCTTCCGATCT'
T7_ADAPTER_ANTISENSE = 'ACATCGAGATCGGAAGAGCGTCGTGTACCCTATAGTGAGTCGTATTAAATTC'
SAMPLE_INDEX_1 = feature('mint.sample','sample_index','whitelist',
                         whitelist='Published Supplemental Information Table S2, footnote a')
RT_PRIMER_ARM = 'AGACGTGTGCTCTTCCGATCT'
PARTIAL_SBS3 = T7_ADAPTER_CORE.split('TAATACGACTCACTATAGGG')[1]


def adapter_scene(*, mark_end=False):
    """Table S2 example and the productive end next to its sample index."""
    index = 'CGATGT'
    sense = [
        Segment('T7 promoter and partial SBS3 core', T7_ADAPTER_CORE),
        Segment('Index 1', index, feature=SAMPLE_INDEX_1),
    ]
    antisense = [
        Segment('Index 1 complement', T7_ADAPTER_ANTISENSE[:len(index)], feature=SAMPLE_INDEX_1),
        Segment('T7 adapter antisense core', T7_ADAPTER_ANTISENSE[len(index):]),
    ]
    sc = Scene()
    sc.strand('T7 sense', sense, label='Table S2 example, T7-adapter_s', mod5='C3 spacer')
    sc.anneal('T7 antisense', antisense, to='T7 sense',
              pair=('T7 adapter antisense core', 'T7 promoter and partial SBS3 core'),
              label='Table S2 example, T7-adapter_as')
    if mark_end:
        sc.ligation_end('T7 sense', 'Index 1', kind='blunt', polarity='3-prime',
                        text='Blunt end next to the index; sense 3′ hydroxyl')
    return sc


def ligated_chromatin(adapter, substrate):
    sense = adapter.strands['T7 sense']
    antisense = adapter.strands['T7 antisense']
    insert = substrate.strands['top'].segs[0]
    opposite = substrate.strands['bottom'].segs[0]
    sc = Scene()
    sc.strand('T7 sense', (*sense.segs, insert), mod5=sense.mod5,
              label='INFERRED — productive selected junction; opposite backbone unassigned')
    sc.anneal('T7 antisense', antisense.segs, to='T7 sense',
              pair=('T7 adapter antisense core', 'T7 promoter and partial SBS3 core'))
    sc.anneal('paired chromatin window', (opposite,), to='T7 sense',
              pair=(opposite.name, insert.name))
    sc.junction('T7 sense', 'Index 1', insert.name, 'Selected adapter–chromatin seal')
    return sc


def t7_transcript_reference():
    promoter = 'TAATACGACTCACTATA'
    sense = adapter_scene().strands['T7 sense'].segs
    initiation = sense[0].top.split(promoter, 1)[1]
    sc = Scene()
    sc.strand('T7 RNA', [
        Segment('Adapter-derived 5′ RNA', initiation.replace('T', 'U'), inferred=True),
        Segment('Transcribed sample index', sense[1].top.replace('T', 'U'),
                feature=SAMPLE_INDEX_1, inferred=True),
        Segment('Chromatin-derived RNA interval', '[RNA insert]', placeholder=True),
    ], label='INFERRED — conditional T7 transcript of the printed adapter example', mod5='triphosphate')
    return sc


def rt_primer_scene():
    sc = Scene()
    sc.strand('RT primer', [
        Segment('Partial SBS12', RT_PRIMER_ARM),
        Segment('Random hexamer', 'NNNNNN'),
    ], label='Table S2 RT primer')
    return sc


def first_strand_cdna(transcript):
    transcribed_arm, sample, _ = transcript.strands['T7 RNA'].segs
    if not transcribed_arm.top.replace('U', 'T').endswith(PARTIAL_SBS3):
        raise ValueError('The selected IVT RNA lacks the partial SBS3 contact')
    sc = Scene()
    sc.strand('cDNA', [
        Segment('RT primer arm', RT_PRIMER_ARM),
        Segment('Random priming tract', 'NNNNNN'),
        Segment('Copied IVT RNA', '[variable cDNA]', placeholder=True, inferred=True),
        Segment('Copied T7 sample barcode', revcomp(sample.top.replace('U', 'T')),
                feature=sample.feature, inferred=True),
        Segment('Copied partial SBS3', revcomp(PARTIAL_SBS3), inferred=True),
    ], label='INFERRED — first strand if copying reaches the example barcode and partial SBS3 arm')
    return sc


def pcr1_forward_contact():
    # Conditional on transcription through the adapter and RT copying that arm.
    template = PARTIAL_SBS3
    if not TRUSEQ_READ1.endswith(template):
        raise ValueError('Table S2 forward contact must reach the primer 3′ end')
    sc = Scene()
    sc.strand('reference', [Segment('candidate copied SBS3 arm', revcomp(template), inferred=True)],
              label='INFERRED — conditional cDNA arm from Table S2')
    sc.anneal('forward', [
        Segment('forward free tail', TRUSEQ_READ1[:-len(template)]),
        Segment('PCR1_for footprint', template),
    ], to='reference', pair=('PCR1_for footprint', 'candidate copied SBS3 arm'),
       unpaired=('forward free tail',))
    return sc


def pcr1_reverse_contact(retained_cdna):
    """Conditional reverse contact on the daughter copied from first-strand cDNA."""
    cdna = Construct(retained_cdna.strands['cDNA'].segs)
    forward = Construct((Segment('PCR1_for', TRUSEQ_READ1),))
    forward_copy = PrimerExtension(
        cdna, forward, len(PARTIAL_SBS3),
        'Conditional PCR1 forward extension through the RT-primer arm.',
    ).product()
    reverse = Construct((Segment('PCR1_rev', TRUSEQ_READ2),))
    return PrimerExtension(
        forward_copy, reverse, len(RT_PRIMER_ARM),
        'PCR1_rev pairs with the complement of the RT-primer arm after forward extension.',
    )


PAGE_FILE = 'mint-chip.html'


def render_page():
    from page import head, info
    from protocol_views import deposited_read_layouts, render_annotations
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    title = 'Mint-ChIP — pooled chromatin and assay libraries'
    plan = graph.sequencing['submitted_assay_library_pool']
    states = graph.materials
    selected = states['h3k27me3_pool_input_selected'].state
    index = index_read_contact(selected)
    route = Workflow(MolecularState('Representative MNase-fragmented chromatin before sample barcoding',
                                    tuple(states['digest_product'].state.rows())), track_graph=False)
    route.react('Attach the T7 adapter carrying the sample barcode',
                states['ligation_product'].state.rows(), name='Sample-barcoded fragment',
                note='The barcode is added before pooling and before splitting the pool across the antibody assays.')
    route.react('Transcribe the sample barcode and the selected genomic interval',
                states['h3k27me3_rna_kept'].state.rows(), name='Recovered H3K27me3 assay RNA',
                note='The H3K27me3 pull-down retains tagged chromatin. T7 copies its sample barcode into RNA before DNA removal.')
    route.react('Reverse-transcribe the RNA carrying the sample barcode',
                states['h3k27me3_rt_product'].state.rows(), name='First-strand cDNA')
    route.react('Copy both adapter-derived ends during PCR1',
                states['h3k27me3_pcr1_product'].state.rows(), name='Conditional PCR1 duplex')
    route.react('Add the PCR2 assay index and recover the library contribution',
                selected.rows(), name='Assay-indexed library for pooling')
    return '\n'.join((
        head(title), f'<main class="wrap" data-protocol-complete="true"><h1>{title}</h1>',
        '<p><a href="01_mint-chip.html">Research notes</a></p>',
        info('Mint-ChIP ligates a T7 adapter carrying a six-base sample barcode to '
             'MNase-fragmented chromatin, pools the barcoded samples, splits the pool across '
             'antibody assays and recovers each pull-down by T7 transcription, reverse '
             'transcription and two PCRs. PCR2 adds an eight-base assay index. The page follows '
             'the H3K27me3 contribution of the four-assay K562 pool and ends at the '
             '<a href="#sequencing-readout">sequencing readout</a>. Table S2 prints the barcode '
             'families; the members used for each library are not assigned in the reviewed '
             'sources, so both identifiers are drawn as placeholders.'),
        '<h2>From the sample-barcoded fragment to the assay library</h2>',
        workflow_panel(route),
        '<details><summary>Full four-assay pooled preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'submitted_assay_library_pool')),
        '</details>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        info('Read 1 begins with the six-base sample barcode, followed by genomic '
             'sequence. The eight-base i7 identifies the ChIP assay. Read 2 supplies '
             'the genomic mate for alignment with trimmed Read 1. The deposited '
             'H3K27me3 reads were already demultiplexed and trimmed. SRR2817285 stores '
             '32 bases for Read 1 and 40 for Read 2.'),
        sp.diagram(Construct(selected.strands['top'].segs),
                   (sp.TRUSEQ['R1'], sp.TRUSEQ['I1'], sp.TRUSEQ['R2']),
                   caption='INFERRED — computed contacts on the selected H3K27me3 '
                           'reference library. The actual barcode members and loaded primers remain open.'),
        read_spec_table((
            read_spec('Read 1', None, 'Six-base inline T7-adapter sample barcode, then genomic sequence',
                      'extract_then_include'),
            read_spec('Index 1 (i7)', None, 'Eight-base PCR assay barcode on the P7 arm', 'demultiplex'),
            read_spec('Read 2', None, 'Genomic mate for alignment with trimmed Read 1', 'include'),
        ), 'Figure S4B shows the sample barcode and PCR assay index in separate reads. '
           'The selected already demultiplexed archive does not establish instrument cycle counts.'),
        '<details><summary>Deposited mate lengths and sample scope</summary>',
        info(plan.limitation),
        deposited_read_layouts(plan),
        '</details>',
        '<details><summary>Conditional assay-index sequencing contact</summary>',
        panel(index.rows(), caption='INFERRED — ' + index.statement),
        '</details>',
        '</section>',
        '</main>',
    ))


def index_read_contact(library):
    """Check the standard index primer on the conditional PCR2 product."""
    primer = Construct([Segment('Illumina index read primer reference', INDEX1_PRIMER, inferred=True)])
    template = Construct(library.strands['bottom'].segs, name='Conditional P7-side PCR2 strand')
    return PrimerExtension(template, primer, len(primer),
                           'The 2015 Illumina multiplexing index primer pairs to the copied SBS12 '
                           'interval and points into the eight-base assay barcode. The selected '
                           'stock and run register remain open.')


def indexed_library_reference():
    """Compute a library from a conditional PCR1 template with both full arms."""
    pcr1_forward_copy = Construct((
        Segment('SBS3', TRUSEQ_READ1, inferred=True),
        Segment('Table S2 example sample index', 'CGATGT', inferred=True, feature=SAMPLE_INDEX_1),
        Segment('Unknown chromatin insert', 'XXXX', placeholder=True),
        Segment('Complementary SBS12', revcomp(TRUSEQ_READ2), inferred=True),
    ))
    reverse = Construct((
        Segment('P7', P7, inferred=True),
        Segment('Table S2 example assay index', 'CTACCAGG', inferred=True, feature=feature(
            'mint.assay.reference', 'feature_barcode', 'whitelist',
            whitelist='Published Supplemental Information Table S2, footnote b')),
        Segment('SBS12', TRUSEQ_READ2, inferred=True),
    ))
    first = PrimerExtension(
        pcr1_forward_copy, reverse, len(TRUSEQ_READ2),
        'Conditional PCR2 reverse contact on the complete PCR1 reference.')
    forward = Construct((
        Segment('P5 and linker', P5[:-4], inferred=True),
        Segment('SBS3', TRUSEQ_READ1, inferred=True),
    ))
    second = PrimerExtension(
        first.product(), forward, len(TRUSEQ_READ1),
        'Conditional PCR2 forward contact after copying the opposite arm.')
    return Scene.duplex(tuple(second.product()), label='INFERRED — conditional indexed PCR2 duplex')


def protocol_graph():
    b=B('Mint-ChIP selected low-MNase pooled chromatin and four assay libraries',AUTHORITY,'Actual native sample cells20ulPBS; titration QC separate/outside production graph');g=b.g
    fragments = Scene.duplex(
        (Segment('nucleosome-associated DNA', 'XXXX', placeholder=True),),
        label='Representative internal duplex of a fragmented nucleosome')
    b.op('digest','20ul2xlysis+MNase/10mMbutyrate; ice20min/37C10min',S.FRAGMENTATION,(b.stock('mnase','Source MNase M0247S'),b.cond('lysis','2x100mMTris8/300mMNaCl/2percentTriton/.2percentdeoxycholate/10mMCaCl2')),state=fragments)
    adapter_source = 'Mint-ChIP manuscript §2, T7-adapter ligation and published Table S2'
    duplex = adapter_scene(mark_end=True)
    sense_scene = Scene()
    sense_scene.strand('T7 sense', list(duplex.strands['T7 sense'].segs), mod5='C3 spacer')
    antisense_scene = Scene()
    antisense_scene.strand('T7 antisense', list(duplex.strands['T7 antisense'].segs))
    sense = g.input('adapter_sense', 'Table S2 source T7 sense adapter',
                    K.OLIGO, state=sense_scene, source=adapter_source)
    antisense = g.input('adapter_antisense', 'Table S2 source T7 antisense adapter',
                        K.OLIGO, state=antisense_scene, source=adapter_source)
    annealed = g.product('adapter_annealed_pool', 'Annealed T7 adapter stock',
                         K.MOLECULAR, state=duplex)
    g.react('anneal_t7_adapter', 'Anneal the T7 adapter strands before preparing frozen aliquots',
            S.HYBRIDIZATION, ((sense, R.TEMPLATE), (antisense, R.STRUCTURAL)),
            (annealed,), source=adapter_source)
    adapter = g.product('adapter_stock',
                        'Selected 4 µL annealed T7 adapter; Table S2 CGATGT family example',
                        K.MOLECULAR, state=annealed.state, chemical_state={
                            'sample_index_1': SAMPLE_INDEX_1,
                            'five_prime_block': 'Source5primeC3 spacer, non-nucleotide',
                        })
    reserve = g.product('adapter_frozen_reserve', 'Other annealed T7 adapter aliquots',
                        K.MOLECULAR, state=annealed.state)
    g.react('t7_adapter_allocate', 'Allocate the selected T7 adapter from the frozen aliquot stock',
            S.SPLIT, ((annealed, R.TEMPLATE),), (adapter, reserve),
            changes_molecule=False, source=adapter_source)
    g.mark_terminal(Terminal(reserve.id, Disposition.STORED, 'Source −20 °C adapter stock.'))
    g.declare_reviewed_scope(('anneal_t7_adapter', 't7_adapter_allocate', 'adapter_stock'),
                             adapter_source)
    # End-It and Fast-Link act in the same source reaction. This represents
    # a ligation-ready intermediate, with no separate physical workup implied.
    repaired = blunt_duplex_scene(
        Construct(b.x.state.strands['top'].segs), five_prime_phosphates=(True, True),
        label='Representative blunt, 5′-phosphorylated chromatin DNA',
    )
    for strand in repaired.strands.values():
        strand.mod3 = 'OH'
    repaired.ligation_end('top', 'nucleosome-associated DNA',
                          kind='blunt', polarity='5-prime', owner='substrate',
                          text='Blunt chromatin 5′ phosphate')
    end_it = b.stock('end_it_mix', 'Source 1.6 µL End-It ER81050 End-Repair Enzyme Mix')
    ligase = b.stock('fast_link_ligase', 'Source 1.6 µL Fast-Link LK6201H DNA ligase')
    nt = b.stock('ligation_nt', 'Source 1.5 mM ATP and 1× NTP mix; sugar composition unassigned',
                 K.MOLECULAR, R.STRUCTURAL)
    buffer = b.cond('ligation_buffer', 'Source 1× kit buffer, 30 mM EGTA and 5 mM sodium butyrate')
    b.op('repair_in_ligation_mix', 'INFERRED — repair fragment ends in the shared T7 ligation mix',
         S.END_REPAIR, (end_it, nt, buffer, (adapter, R.STRUCTURAL), ligase), state=repaired,
         product='Selected repaired chromatin ends in the same ligation mixture')
    g.declare_reviewed_scope(('repair_in_ligation_mix',), adapter_source)
    geometry = AdapterLigationGeometry.known(
        'blunt', b.x.state, adapter.state,
        statement='The named End-It mix supplies blunt, phosphorylated chromatin ends. '
                  'Table S2 supports the productive adapter end next to the index. '
                  'The status of the opposing backbone is unassigned.')
    b.op('ligation', 'Ligate the T7 adapter in the same reaction (80 µL, 2 h)',
         S.LIGATION, ((adapter, R.STRUCTURAL), ligase, nt, buffer), geometry=geometry,
         state=ligated_chromatin(adapter.state, b.x.state))
    tagged_chromatin = b.x.state
    sample=b.op('sample_dilute','Add80ul dilutionbuffer +5mMbutyrate',S.GENERIC,(b.cond('sample_dilution','50mMTris8/150mMNaCl/1percentTriton/50mMEGTA/50mMEDTA/.1percentdeoxycholate'),), state=tagged_chromatin)
    carrier=g.input('carrier_cells','Actual independent unlabeled carrier cells up to400000 perChIP',K.BIOLOGICAL);b.x=carrier
    b.op('carrier_digest','Carrier lysed/digested concurrently at selected MNase condition',S.FRAGMENTATION,(b.stock('carrier_mnase','Actual separately allocated MNase'),b.cond('carrier_lysis','Source same lysis/ice20min/37C10min')))
    b.op('carrier_no_adapter','Carrier receives40ulwater/30mMEGTA/5mMbutyrate, NO T7adapter',S.GENERIC,(b.cond('carrier_stop','Source carrier water/EGTA/butyrate; no ligase/adapters claimed'),))
    carrier=b.op('carrier_dilute','Carrier receives80ul dilutionbuffer',S.GENERIC,(b.cond('carrier_dilution','Source same dilutionbuffer+5mMbutyrate'),))
    other=g.input('other_indexed','Other actually indexed chromatin samples from SAME low-MNase pool; their upstream factories outside selected boundary',K.MOLECULAR)
    chromatin_pool_rows = (
        *sample.state.rows(),
        Row(chunks=[('Independent low-MNase chromatin samples with other T7 sample barcodes', None, False)]),
        Row(chunks=[('Independent carrier chromatin lacking a T7 barcode', None, False)]),
    )
    pooled=g.product('chromatin_pool','Actual source low-MNase indexed chromatin plus unlabeled carrier pool; high-MNase pool remains separate',
                     K.MOLECULAR, state=chromatin_pool_rows)
    g.react('pool_samples','Pool source low-MNase indexed samples then add carrier',S.POOL,
            ((sample,R.TEMPLATE),(other,R.TEMPLATE),(carrier,R.TEMPLATE)),(pooled,),changes_molecule=False)
    names=('h3','h3k4me3','h3k27ac','h3k27me3')
    parts=tuple(g.product(n+'_chromatin','Actual pooled chromatin assay allocation '+n,
                          K.MOLECULAR,state=pooled.state) for n in names)
    g.react('split_assays','Split actual common pool for four ChIPs; proportions unassigned',S.SPLIT,
            ((pooled,R.TEMPLATE),),parts,changes_molecule=False)
    libraries=[]
    for name,start,ab in zip(names,parts,('5ulAbcam1791','1ulMillipore07-473','2ulActiveMotif39133','5ulMillipore07-449')):
        b.x = start
        b.op(name+'_ab', 'Source '+ab+' overnight4C', S.BINDING,
             (b.stock(name+'_abstock','Actual antibody '+ab,K.MOLECULAR,R.STRUCTURAL),
              b.cond(name+'_abcond','Rotate overnight4C')), state=start.state)
        bound=g.product(name+'_bound','Actual ProteinG retained fraction, occupancy/carryover unassigned',K.MOLECULAR,state=b.x.state);flow=g.product(name+'_flow','Actual nonretained fraction',K.WASTE)
        g.react(name+'_capture','25ulProteinG Dynabeads2–4h4C',S.AFFINITY_CAPTURE,((b.x,R.TEMPLATE),b.stock(name+'_beads','Actual25ulProteinG',K.SELECTION,R.SELECTION)),(bound,flow));g.discard(flow,'Source magnetic nonretained fraction');b.x=bound
        b.clean(name+'_wash', 'Wash the captured chromatin with the first RIPA aliquot', state=b.x.state)
        b.clean(name+'_second_ripa_wash', 'Wash the retained beads with the second RIPA aliquot',
                state=b.x.state)
        g.declare_reviewed_scope((name + '_second_ripa_wash_condition', name + '_second_ripa_wash'),
                                 'Mint-ChIP manuscript PMC4707994 Methods line 156, DNA isolation')
        b.clean(name+'_high_salt_wash', 'Wash with 200 µL RIPA buffer containing 360 mM NaCl', state=b.x.state)
        b.clean(name+'_licl_wash', 'Wash with 200 µL buffer containing 250 mM LiCl', state=b.x.state)
        b.clean(name+'_te_wash', 'Wash with 200 µL TE buffer before elution', state=b.x.state)
        b.op(name+'_elute', 'Treat the washed beads with Proteinase K at 62 °C for 1 h',
             S.DEPROTEINIZATION,
             (b.stock(name+'_pk', '0.25 mg/mL Proteinase K'),
              b.cond(name+'_elution', '10 mM Tris pH 8, 1 mM EDTA, 0.1% SDS, 300 mM NaCl')),
             product='DNA released into elution buffer with residual bead material',
             state=b.x.state)
        eluate = g.product(name+'_eluate', 'Recovered ChIP DNA eluate',
                           K.MOLECULAR, state=b.x.state)
        bead_residue = g.product(name+'_bead_residue', 'Residual Protein G bead fraction', K.MOLECULAR)
        g.react(name+'_recover_eluate', 'Recover the DNA eluate for SPRI cleanup',
                S.CLEANUP, ((b.x, R.TEMPLATE),), (eluate, bead_residue),
                reason='The source recovers eluted DNA before SPRI cleanup. Collection details are unresolved.')
        g.mark_terminal(Terminal(bead_residue.id, Disposition.UNRESOLVED,
                                 'Later fate of the residual bead fraction is unresolved.'))
        b.x = eluate
        b.clean(name+'_dna','1xSPRI >100bp', state=eluate.state)
        transcript = t7_transcript_reference()
        transcript.strand('other material', [Segment('Residual IVT material',
                          '[DNA templates and reaction companions]', placeholder=True)])
        b.op(name + '_ivt', 'INFERRED transcript view — HiScribe T7 transcription',
             S.TRANSCRIPTION, (b.stock(name + '_t7', 'T7 RNA polymerase mix'),
                               b.stock(name + '_rntp', 'Kit NTP buffer mix', K.MOLECULAR, R.NUCLEOTIDES)),
             product='T7 RNA and residual DNA, including carrier DNA; exact occupancy remains open',
             state=transcript)
        g.declare_reviewed_scope((name + '_ivt', name + '_t7', name + '_rntp'),
                                 'Mint-ChIP manuscript §5 and published Table S2; NEB E2050 promoter reference')
        b.op(name+'_dnase', 'Digest template DNA before Silane RNA recovery', S.DIGESTION,
             (b.stock(name+'_dnase_stock', 'Actual IVT kit DNase'),),
             product='Transcribed RNA after DNase exposure; residual DNA and products unassigned',
             state=t7_transcript_reference())
        rna_cleanup_source = 'Published MINT-ChIP Methods §5, in vitro transcription'
        silane = g.input(name+'_rna_silane','Silane beads, Life Technologies 37002D',
                         K.SELECTION,source=rna_cleanup_source)
        rna = g.product(name+'_rna_kept','Silane-recovered RNA eluate for reverse transcription',
                        K.MOLECULAR,state=b.x.state,inferred=True)
        washes = g.product(name+'_rna_waste','Unretained Silane extract and wash fractions',K.WASTE)
        g.react(name+'_rna','Isolate transcribed RNA and transfer its Silane eluate',
                S.CLEANUP,((b.x,R.TEMPLATE),(silane,R.SELECTION)),(rna,washes),
                changes_molecule=False,source=rna_cleanup_source)
        g.discard(washes,'Separated before reverse transcription; exact composition remains open.')
        g.declare_reviewed_scope((silane.id,name+'_rna'),rna_cleanup_source)
        b.x = rna

        rt_reference = ('Mint-ChIP manuscript §6 and SuperScript III First-Strand Synthesis '
                        'SuperMix 18080-400, MAN0001347 Rev. A.0, p. 2, steps 2–6.')
        rt_primer = g.input(name+'_rtprimer', 'Table S2 source RT primer with random hexamer',
                            K.OLIGO, state=rt_primer_scene(), source=rt_reference)
        annealing_buffer = g.input(name+'_rt_annealing_buffer', 'Reference kit Annealing Buffer',
                                   K.CONDITION, source=rt_reference, inferred=True)
        primed = g.product(name+'_rt_primed', 'IVT RNA and the annealed custom RT primer',
                           K.MOLECULAR, inferred=True)
        g.react(name+'_rt_anneal', 'INFERRED — anneal the Table S2 primer to the recovered IVT RNA',
                S.HYBRIDIZATION, ((b.x,R.TEMPLATE),(rt_primer,R.STRUCTURAL),
                                  (annealing_buffer,R.CONDITION)), (primed,), source=rt_reference)
        enzyme_mix = g.input(name+'_rtmix', 'Reference SuperScript III/RNaseOUT enzyme mix',
                             K.CATALYST, source=rt_reference, inferred=True)
        reaction_mix = g.input(name+'_rt_reaction_mix', 'Reference First-Strand Reaction Mix',
                               K.MOLECULAR, source=rt_reference, inferred=True)
        cdna = g.product(name+'_rt_product', 'First-strand cDNA and retained reaction companions',
                         K.MOLECULAR, state=first_strand_cdna(rna.state), inferred=True)
        g.react(name+'_rt', 'Reverse-transcribe the primed IVT RNA', S.REVERSE_TRANSCRIPTION,
                ((primed,R.TEMPLATE),(primed,R.SELF_PRIMER),(enzyme_mix,R.CATALYST),
                 (reaction_mix,R.STRUCTURAL)), (cdna,), source=rt_reference)
        heat = g.input(name+'_rt_heat', 'Reference heat termination of reverse transcription',
                       K.CONDITION, source=rt_reference, inferred=True)
        terminated = g.product(name+'_rt_terminated', 'Heat-terminated first-strand preparation',
                               K.MOLECULAR, state=cdna.state, inferred=True)
        g.react(name+'_rt_terminate', 'INFERRED — heat-terminate first-strand synthesis',
                S.THERMAL_TREATMENT, ((cdna,R.TEMPLATE),(heat,R.CONDITION)),
                (terminated,), source=rt_reference)
        g.declare_reviewed_scope(tuple(name+suffix for suffix in (
            '_rtprimer', '_rt_annealing_buffer', '_rt_anneal', '_rtmix',
            '_rt_reaction_mix', '_rt', '_rt_heat', '_rt_terminate',
        )), rt_reference)
        b.x = terminated
        b.clean(name+'_cdna','1× SPRI, retain cDNA above 100 bp',state=b.x.state)
        pcr_mix_ports = {}
        for round_number in (1, 2):
            stem = f'{name}_pcrmix{round_number}'
            stock = g.input(stem, 'Agilent 600850 PfuUltra II master mix aliquot', K.MOLECULAR)
            catalyst = g.product(stem + '_catalyst', 'Polymerase from that aliquot', K.CATALYST)
            enhancer = g.product(stem + '_enhancer', 'ArchaeMaxx enhancing factor in that aliquot',
                                 K.MOLECULAR)
            nt = g.product(stem + '_nt', 'dNTPs from that aliquot', K.MOLECULAR)
            buffer = g.product(stem + '_buffer', 'Magnesium-containing buffer from that aliquot', K.CONDITION)
            g.react(stem + '_components', 'Identify the supplied PCR mix components', S.GENERIC,
                    ((stock, R.TEMPLATE),), (catalyst, nt, buffer, enhancer), changes_molecule=False,
                    source='Agilent PfuUltra II Hotstart PCR Master Mix, catalog 600850, p. 1')
            g.declare_reviewed_scope((stem + '_components',), 'Agilent 600850 manual p. 1')
            pcr_mix_ports[round_number] = ((catalyst, R.CATALYST), (nt, R.STRUCTURAL), (buffer, R.CONDITION),
                                           (enhancer, R.STRUCTURAL))
        pcr1_primers = []
        for key, sequence in (('for',TRUSEQ_READ1),('rev',TRUSEQ_READ2)):
            primer = Construct((Segment('PCR1_' + key, sequence),))
            pcr1_primers.append(b.stock(name+'_pcr1_'+key,'Source 0.2 µM PCR1_'+key,
                                      K.OLIGO,R.STRUCTURAL,state=primer))
        reverse_contact = pcr1_reverse_contact(b.x.state)
        product_parts = tuple(
            Segment('Copied IVT RNA interval', 'N' * 12, placeholder=True, inferred=True)
            if part.top.startswith('[') else part
            for part in reverse_contact.product().segments
        )
        pcr1_view = Scene.duplex(
            product_parts, label='INFERRED — representative PCR1 product; insert length unresolved',
        )
        b.op(name+'_pcr1','INFERRED — PCR1, up to 12 cycles (usually six)',
             S.PCR,(*pcr_mix_ports[1], *pcr1_primers), state=pcr1_view,
             geometry=StrandPCRGeometry(
                 b.x.state,
                 (PCRStrandContact(
                     'cDNA', pcr1_primers[0][0].id,
                     pcr1_primers[0][0].state,
                     len(PARTIAL_SBS3),
                 ),),
                 'PCR1_for pairs to the partial SBS3 interval in the selected cDNA. '
                 'The opposite reference contact needs the first PCR copy. Actual '
                 'occupied products and precursor fractions remain open.'))
        g.annotate(DetailView(name + '_pcr1', 'INFERRED — PCR1 reverse contact after forward extension',
                              reverse_contact.statement + ' The actual molecular occupancy remains open.',
                              reverse_contact.rows()))
        b.clean(name+'_postpcr1','1× SPRI, retain DNA above 100 bp',state=pcr1_view)
        b.split(name+'_pcr2_input','Actual 2–40 ng from PCR1 DNA stock',
                'Actual 2–40 ng PCR2 input','Untransferred PCR1 stock; fate unassigned',
                state=pcr1_view)
        pcr2_forward = Construct((
            Segment('P5 and linker', P5[:-4]),
            Segment('SBS3 annealing arm', TRUSEQ_READ1),
        ), name='Table S2 PCR2_for')
        pcr2_reverse = Construct((
            Segment('P7', P7),
            Segment('Index 2', 'CTACCAGG', feature=feature(
                'mint.assay.' + name, 'feature_barcode', 'whitelist',
                whitelist='Published Supplemental Information Table S2, footnote b')),
            Segment('SBS12 annealing arm', TRUSEQ_READ2),
        ), name='Table S2 PCR2_rev example; assay-specific member unassigned')
        retained_pcr1 = b.x.state
        reverse_copy = PrimerExtension(
            Construct(retained_pcr1.strands['bottom'].segs), pcr2_reverse, len(TRUSEQ_READ2),
            'The indexed primer copies the retained PCR1 reference strand.')
        forward_copy = PrimerExtension(
            reverse_copy.product(), pcr2_forward, len(TRUSEQ_READ1),
            'The opposite primer copies the indexed daughter.')
        identifier_roles = {SAMPLE_INDEX_1, pcr2_reverse.segments[1].feature}
        amplified_pcr2 = Scene.duplex([
            replace(part, inferred=True, top='N' * len(part), placeholder=True)
            if part.feature in identifier_roles else replace(part, inferred=True)
            for part in forward_copy.product()
        ], label='INFERRED — retained barcode intervals of the ' + name + ' PCR2 class')
        amplified_pcr2.note('top', 'The illustrated copy starts Read 1 at the inline '
                                   'sample barcode. The selected sample and assay '
                                   'barcode members remain unresolved.')
        forward = b.stock(name + '_pcr2_forward', 'Table S2 forward primer, 0.2 µM in PCR2',
                          K.OLIGO, R.STRUCTURAL, state=pcr2_forward)
        reverse = b.stock(name + '_pcr2_reverse', 'Table S2 assay-indexed reverse primer family, 0.2 µM in PCR2',
                          K.OLIGO, R.STRUCTURAL, state=pcr2_reverse)
        geometry = StrandPCRGeometry(
            retained_pcr1,
            (PCRStrandContact('top', forward[0].id, pcr2_forward,
                              len(TRUSEQ_READ1)),
             PCRStrandContact('bottom', reverse[0].id, pcr2_reverse,
                              len(TRUSEQ_READ2))),
            'The terminal sites are checked on the retained representative PCR1 duplex, '
            'conditional on PCR1 founder and reciprocal copying. The native fraction '
            'carrying both arms and the assay-index member remain unresolved.',
        )
        b.op(name + '_pcr2', 'INFERRED — PCR2, up to 12 cycles (usually eight)', S.PCR,
             (*pcr_mix_ports[2], forward, reverse), state=amplified_pcr2, geometry=geometry)
        g.declare_reviewed_scope(tuple(name + suffix for suffix in (
            '_pcr1_for', '_pcr1_rev', '_pcrmix1', '_pcr1', '_postpcr1_condition', '_postpcr1',
            '_pcr2_input', '_pcrmix2', '_pcr2_forward', '_pcr2_reverse', '_pcr2',
        )), 'Published library amplification Methods and Supplemental Information Table S2')
        cleanup_source = 'Published Library construction Methods, double SPRI after PCR2'
        first_ratio = g.input(name + '_postpcr2_upper_condition', '0.6× SPRI upper cutoff', K.SELECTION)
        soluble = g.product(name + '_postpcr2_soluble', 'First SPRI supernatant carried into lower cutoff',
                            K.MOLECULAR, state=b.x.state, inferred=True)
        larger = g.product(name + '_postpcr2_large', 'Excluded larger-DNA bead fraction', K.WASTE,
                           inferred=True)
        g.react(name + '_postpcr2_upper', 'INFERRED — retain supernatant after the upper cutoff',
                S.SELECTION, ((b.x, R.TEMPLATE), (first_ratio, R.SELECTION)), (soluble, larger))
        g.discard(larger, 'Excluded by the reference double-sided size selection.')
        b.x = soluble
        b.clean(name + '_postpcr2', 'INFERRED — recover the 200–700 bp library from the 0.95× step',
                state=soluble.state)
        g.declare_reviewed_scope((name + '_postpcr2_upper_condition', name + '_postpcr2_upper',
                                  name + '_postpcr2_condition', name + '_postpcr2'), cleanup_source)
        qc_source = 'Published MINT-ChIP Library construction Methods, JATS line 168'
        assay = g.product(name + '_qc_assay', 'Library material for reported analytical checks', K.QC,
                          state=b.x.state)
        retained = g.product(name + '_qc_retained', 'Indexed material retained for pooling', K.MOLECULAR,
                             state=b.x.state)
        g.react(name + '_qc', 'Allocate an aliquot for library quantification',
                S.SPLIT, ((b.x, R.TEMPLATE),), (assay, retained), source=qc_source)
        instrument = g.input(name + '_qc_method', 'Qubit, Agilent Bioanalyzer and/or KAPA KK4835 as reported',
                             K.CONDITION, source=qc_source)
        measured = g.product(name + '_qc_measured', 'Assayed material outside the pooled library', K.QC)
        g.react(name + '_measure_qc', 'Quantify a separate library aliquot',
                S.GENERIC, ((assay, R.TEMPLATE), (instrument, R.CONDITION)), (measured,),
                changes_molecule=False, source=qc_source)
        g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Actual per-assay instrument choice and volume remain open.'))
        g.declare_reviewed_scope((name + '_qc', instrument.id, name + '_measure_qc'), qc_source)
        b.x = retained
        b.split(name+'_pool_input','Select actual assay-library pool contribution, source quantities unassigned','Actual aliquot contributing to final assay pool','Actual untransferred postQC assay-library stock; fate unassigned');libraries.append(b.x)
    pool_rows = []
    for library in libraries:
        if pool_rows:
            pool_rows.append(Row())
        pool_rows.extend(library.state.rows())
    final=g.product('assay_library_pool','Actual indexed assay-library sequencing pool; pooling amounts unassembled',
                    K.LIBRARY,state=tuple(pool_rows))
    g.react('pool_assay_libraries','Pool assay-indexed libraries for paired-end sequencing',S.POOL,
            tuple((library,R.TEMPLATE) for library in libraries),(final,),changes_molecule=False)
    run_source = ('MINT-ChIP manuscript PMC4707994, Data processing – demultiplexing and alignment; '
                  'published Figure S4B and Table S2; matched GSM1918596 and SRR2817285')
    platform = g.input('illumina_platform', 'Illumina NextSeq 500 for the matched H3K27me3 library',
                       K.CONDITION, source=run_source)
    submitted = g.product('submitted_assay_library_pool', 'Pooled assay libraries at sequencing',
                          K.LIBRARY, state=final.state)
    g.react('submit_pool', 'Submit the pooled assay libraries for paired-end sequencing',
            S.GENERIC, ((final, R.TEMPLATE), (platform, R.CONDITION)), (submitted,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((platform.id, 'submit_pool', submitted.id), run_source)
    g.sequence(submitted,SequencingPlan(acquired_roles=('Read 1', 'Index 1 (i7)', 'Read 2'),
        deposited_reads=(DepositedReadLayout('SRR2817285', (('Read 1', 32), ('Read 2', 40)),
            'https://www.ebi.ac.uk/ena/browser/api/xml/SRR2817285'),),
        read_uses={
            'Read 1': 'First six bases identify the T7-adapter sample barcode and are trimmed '
                      'before paired-end alignment.',
            'Index 1 (i7)': 'Demultiplex the assay-specific PCR barcode with the Illumina index read.',
            'Read 2': 'The mate is recovered by read identifier after Read 1 sample demultiplexing '
                      'and is used with the trimmed Read 1 for paired-end alignment.',
        },
        limitation='GSM1918596 identifies NextSeq 500 and the Ad_BC05 sample code for the '
                   '500-cell, 4-unit MNase H3K27me3 contribution in four-assay Exp004-2. '
                   'The deposited mate lengths describe already demultiplexed, trimmed reads. '
                   'The BC05 nucleotide assignment, exact PCR index and physical run cycles remain open.'))
    g.declare_reviewed_scope(
        ('source', 'mnase', 'lysis', 'digest', 'carrier_cells', 'carrier_mnase',
         'carrier_lysis', 'carrier_digest'),
        'Mint-ChIP manuscript PMC4707994 Methods line 144, MNase treatment of sample and carrier cells.')
    g.declare_reviewed_scope(
        ('adapter_sense', 'adapter_antisense', 'end_it_mix', 'fast_link_ligase',
         'ligation_nt', 'ligation_buffer', 'ligation', 'sample_dilution', 'sample_dilute',
         'carrier_stop', 'carrier_no_adapter', 'carrier_dilution', 'carrier_dilute'),
        'Mint-ChIP manuscript PMC4707994 Methods line 148 and published Table S2, '
        'adapter stocks, common repair/ligation tube and unligated carrier treatment.')
    g.declare_reviewed_scope(
        ('other_indexed', 'pool_samples', 'split_assays'),
        'Mint-ChIP manuscript PMC4707994 Methods line 152 and published Fig. S4A, '
        'selected low-MNase pool and the four separate ChIP assays.')
    for name in names:
        g.declare_reviewed_scope(
            tuple(name + suffix for suffix in ('_abstock', '_abcond', '_ab')),
            'Mint-ChIP manuscript PMC4707994 Methods line 152, antibody selection and incubation.')
        g.declare_reviewed_scope(
            tuple(name + suffix for suffix in (
                '_beads', '_capture', '_wash_condition', '_wash', '_high_salt_wash_condition',
                '_high_salt_wash', '_licl_wash_condition', '_licl_wash', '_te_wash_condition',
                '_te_wash', '_pk', '_elution', '_elute', '_recover_eluate', '_dna_condition', '_dna')),
            'Mint-ChIP manuscript PMC4707994 Methods line 156, parallel ChIP bead recovery, '
            'five washes, Proteinase K elution and 1× SPRI workup.')
        g.declare_reviewed_scope(
            (name + '_dnase_stock', name + '_dnase'),
            'Mint-ChIP manuscript PMC4707994 Methods line 160, same-kit DNase after transcription.')
        g.declare_reviewed_scope(
            (name + '_cdna_condition', name + '_cdna'),
            'Mint-ChIP manuscript PMC4707994 Methods line 164, 1× SPRI cleanup after RT.')
        g.declare_reviewed_scope(
            (name + '_pool_input',),
            'Mint-ChIP manuscript PMC4707994 Results line 82, assay-indexed library contribution.')
    g.declare_reviewed_scope(
        ('pool_assay_libraries',),
        'Mint-ChIP manuscript PMC4707994 Results line 82, library combination before sequencing.')
    g.add_source_item(SourceItem(
        'identifier_scope', 'Study-specific index assignments and native contacts in the selected K562 pool',
        'Table S2 lists the T7 stock barcodes and assay PCR primer orders. Figure S4B places '
        'the six-base T7 sample barcode at the start of Read 1 and assigns the PCR index '
        'to standard Illumina demultiplexing. The explicit barcode 1–6 assignment in '
        'Figure 1D is for a separate human–mouse, three-assay comparison. The selected '
        'four-assay K562 pool now includes the exact H3K27me3 archive match, which supplies the '
        'Ad_BC05 label and deposited mate lengths. Exact per-library barcode nucleotides, occupied '
        'junctions and the physical acquisition recipe remain open. Figure S4A is another distinct '
        'design with 24 inputs split over two MNase pools and three assays per pool. '
        'Its six distinct PCR labels establish that design only.'))
    g.cover_source_item(SourceCoverage(
        'identifier_scope', 'modelled', 'submitted_assay_library_pool',
        'Reviewed 2026-12-20: published Table S2 prints the 12-member T7 sample-barcode family '
        'and the 16-member PCR barcode family. Figure S4B places the sample barcode at the start '
        'of Read 1 and the PCR barcode in the standard Illumina index read. The ENA descriptor '
        'for SRR2817285 carries the Ad_BC05 label. A bounded sample of 20,000 read pairs from '
        'that run shows already demultiplexed reads with the inline barcode removed, so the reads '
        'cannot assign the BC05 nucleotides. The reviewed sources do not state which listed member '
        'BC05 denotes. The graph therefore draws both identifiers as source-backed family '
        'placeholders with whitelist features, and the per-library members remain open questions, '
        'not absence claims. The standard Illumina index-read chemistry follows the 2026-12-20 '
        'vendor rule.'))
    return g

# Metadata columns interrupt the printed sequence in the extracted Table S2.
SOURCE_OLIGO_EXCEPTIONS = {
    f'{assay}_pcr2_{direction}': 'Table S2 orders the whole primer across two continued rows '
                                'interrupted by the role column. The local selftest checks '
                                'the joined sequence against those rows.'
    for assay in ('h3', 'h3k4me3', 'h3k27ac', 'h3k27me3')
    for direction in ('forward', 'reverse')
}


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();c('Carrier factory is independent',g.steps['carrier_digest'].inputs[0].material,'carrier_cells');c('Sample pool follows source ligation',g.steps['pool_samples'].inputs[0].material,'sample_dilute_product');c('Four actual assay allocations',len(g.steps['split_assays'].outputs),4);c('Final actual assay pool',len(g.steps['pool_assay_libraries'].inputs),4);c('DNase after IVT',g.steps['h3_dnase'].inputs[0].material,'h3_ivt_product');c('PCR2 consumes selected stock allocation',g.steps['h3_pcr2'].inputs[0].material,'h3_pcr2_input_selected');c('Pool uses selected assay aliquot',g.steps['pool_assay_libraries'].inputs[0].material,'h3_pool_input_selected');c('C3 block source-known',g.materials['adapter_stock'].chemical_state['five_prime_block'].startswith('Source5primeC3'),True)
    repaired = g.materials[g.steps['ligation'].inputs[0].material]
    c('Same-pot ligation uses the state produced by repair',
      g.steps['ligation'].geometry.scenes[0] is repaired.state, True)
    plan = g.sequencing['submitted_assay_library_pool']
    c('Deposited mate lengths stay separate from the acquired cycle mask',
      (plan.deposited_reads[0].accession, plan.deposited_reads[0].reads, plan.read_lengths),
      ('SRR2817285', (('Read 1', 32), ('Read 2', 40)), {}))
    p=sources_root()/Path(__file__).resolve().parents[1].name/'j.molcel.2015.11.003_PMC4707994.xml.txt'
    if have(c,Source(p,'https://doi.org/10.1016/j.molcel.2015.11.003')):
        t=p.read_text();c('Original carrier receives water','instead of ligation mix' in t,True);c('Original two separate MNase pools','pool 1' in t and 'pool 2' in t,True)
    table = p.with_name('publisher-S1097276515008631-mmc1.pdf.txt')
    if have(c, Source(table, 'Published Supplemental Information, Table S2')):
        import re
        for direction, suffix in (('forward', 'for'), ('reverse', 'rev')):
            # Separate sequence continuations from the adjacent role text.
            label = 'PCR2_' + suffix
            body = g.materials['h3_pcr2_' + direction].state.top()
            printed = re.search(
                r'^([ACGT]{35,})[^\n]*\n' + label + r'\n(?:[a-z]\n|\(index[^\n]*\n)*([ACGT]{15,})',
                table.read_text(), re.M)
            c('Whole Table S2 order ' + label, ''.join(printed.groups()) if printed else None, body)
    c('Selected graph is publishable',g.publication_problems(),[]);c.report()
if __name__=='__main__':selftest()
