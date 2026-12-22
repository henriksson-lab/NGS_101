"""NAIL-seq source-owned sequential-label and two-fraction library graph."""
from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      feature, panel, revcomp, workflow_from_protocol_graph, workflow_panel)
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,DetailView,SourceItem,SequencingPlan,DepositedReadLayout,Terminal,Disposition,AnnotationSlot,SourceCoverage
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, StrandPCRGeometry
class B:
    def __init__(self,title,authority,start):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',start,K.BIOLOGICAL,primary=True)
    def stock(self,key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind,inputs=(),geometry=None,product='Source mixture with incomplete/unreacted classes; occupancy and recovery unassigned',reason=None,*,state=None):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state);kw={}
        if reason is not None:kw['reason']=reason
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self,key,label):
        y=self.g.product(key+'_kept','Actual retained source fraction; yield/carryover unassigned',K.MOLECULAR,state=self.x.state);w=self.g.product(key+'_waste','Actual separated workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label)),(y,w));self.g.discard(w,'Actual separation only, not perfect specificity or complete molecular cleanup.');self.x=y

from illumina import P5,P7,P7_RC,TRUSEQ_READ1,TRUSEQ_READ2
AUTHORITY='PublishedPMC8188667main169–183; publishedSI1FigS1c/d actualp1/captionp2; originalAdditionalfile5TableS4 workbook. Three originals only.'
TAG_SOURCE = 'NAIL-seq Methods and Table S4; cited Yin 2019 PCR amplification for Illumina sequencing'
PAIRED_ARCHIVES = {
    'brdu': ('GSM5322387', 'SRR14585513'),
    'edu': ('GSM5322386', 'SRR14585512'),
}
CORE='CCACGCGTGCTCTACA'
BARCODE='NNNTNNNNANNNNTNNN'
BA1_UP=CORE+BARCODE+'AGATCGGAAGAGCGTCGTGTAGGGAAAGAGT'
BA1_DOWN=revcomp(CORE)+'N'*6
BA2_UP=TRUSEQ_READ2[3:]
BA2_DOWN='N'*6+revcomp(BA2_UP)
P5_I5=P5+TRUSEQ_READ1[:22]
P7_I7=P7+'N'*6+TRUSEQ_READ2[:23]
SOURCE_ORDERINGS={'Bridge Adapter-1-up':"5'P-"+BA1_UP+'-NH2','Bridge Adapter-1-down':"5'-"+BA1_DOWN+'-NH2','Bridge Adapter-2-up':"5'-"+BA2_UP,'Bridge Adapter-2-down':"5'-"+BA2_DOWN+'-NH2','P5-I5':"5'-"+P5_I5,'P7-I7-Index':"5'-"+P7_I7}
RMB_FEATURE = feature('nail.bridge_rmb', 'umi', 'degenerate',
                      note='Random molecular barcode (RMB) of Bridge Adapter-1; the Methods '
                           'collapse PCR duplicates on it after stitching the reads.')
REF70 = ('Yin et al. 2019, Cell Discov 5:18 (PEM-seq, NAIL-seq ref. 70), PMC6434046 Materials and '
         'methods, Bridge adapter ligation and PCR amplification for Illumina sequencing, and '
         'Supplementary Table oligo list')


def library_construct():
    """Selected NAIL amplicon assembled from the Table S4 bridge and primer orders.

    P5-I5 primes on the Bridge-1 tail of the captured strand; its copy runs through
    the RMB, the Bridge-1 core, the genomic interval and Bridge-2. P7-I7-Index primes
    on the copied Bridge-2. The two primers supply both outer ends.
    """
    tail = BA1_UP[len(CORE + BARCODE):]
    copied_tail = revcomp(tail)[len(TRUSEQ_READ1[2:22]):]
    if P5_I5[len(P5):][2:] + copied_tail != TRUSEQ_READ1[2:]:
        raise AssertionError('P5-I5 and the copied Bridge-1 tail do not rebuild the Read 1 site')
    copied_bridge2 = revcomp(BA2_UP)
    primer_rc = revcomp(P7_I7[len(P7) + 6:])
    contact = 20
    if not copied_bridge2.endswith(primer_rc[:contact]):
        raise AssertionError('P7-I7-Index 3′ region does not pair with the copied Bridge-2')
    overhang = primer_rc[contact:]
    return Construct([
        Segment('P5', P5),
        Segment('P5-I5 priming tail', P5_I5[len(P5):]),
        Segment('copied Bridge-1 tail', copied_tail, inferred=True),
        Segment('Bridge-1 RMB (copy)', revcomp(BARCODE), placeholder=True, inferred=True,
                feature=RMB_FEATURE),
        Segment('copied Bridge-1 core', revcomp(CORE), inferred=True),
        Segment('genomic interval (copy of captured strand)', 'X' * 24, placeholder=True),
        Segment('copied Bridge-2', copied_bridge2, inferred=True),
        Segment('P7-I7 overhang', overhang),
        Segment('i7 index', 'N' * 6, placeholder=True,
                feature=feature('nail.i7', 'sample_index', 'unknown',
                                note='Six-base window of the P7-I7-Index order; study indexes unassigned')),
        Segment('P7 (complement)', P7_RC),
    ], name='Selected NAIL library (top strand)')


def adapter(which):
    s=Scene()
    if which==1:
        s.strand('up',[Segment('duplex core',CORE),Segment('source inline barcode',BARCODE,placeholder=True,feature=RMB_FEATURE),Segment('source tail',BA1_UP[len(CORE+BARCODE):])],mod5='P',mod3='NH2')
        s.anneal('down',[Segment('paired core',BA1_DOWN[:-6]),Segment('random splint','N'*6,placeholder=True,note='Random splint; not automatically an identifier')],to='up',pair=('paired core','duplex core'),unpaired=('random splint',),mod3='NH2')
        s.ligation_end('up','duplex core',kind='splinted',polarity='5-prime',owner='adapter',text='Source Bridge1up5P; adjacent N6 splint supplied, occupied DNA3end/full junction unassembled')
    elif which==2:
        s.strand('up',[Segment('duplex core',BA2_UP)],mod3='OH — unmodified source DNA ordering')
        s.anneal('down',[Segment('random splint','N'*6,placeholder=True,note='Random splint; not automatically an identifier'),Segment('paired core',BA2_DOWN[6:])],to='up',pair=('paired core','duplex core'),unpaired=('random splint',),mod3='NH2')
        s.ligation_end('up','duplex core',kind='splinted',polarity='3-prime',owner='adapter',text='Bridge2 unmodifiedDNA3OH interpretation; N6splint present, occupied substrate5P/junction unassembled')
    else:raise ValueError('Two source bridge types only')
    return s

def primer(seq):
    s=Scene()
    if seq==P7_I7:
        segs=[Segment('P7',P7),Segment('source i7 index','N'*6,placeholder=True,feature=feature('nail.i7','sample_index','unknown',note='Actual study index unassigned')),Segment('source priming tail',TRUSEQ_READ2[:23])]
    elif seq==P5_I5:segs=[Segment('P5',P5),Segment('fixed source tail',TRUSEQ_READ1[:22],note='No variable i5 window is printed despite P5-I5 name')]
    else:raise ValueError('Source primers only')
    s.strand('primer',segs);return s

def copied_bridge_two_footprint(precursor, primer_stock):
    bridge_segments = precursor.strands['bridge-tagged DNA'].segs
    handle = revcomp(bridge_segments[0].top[:20])
    footprint = primer_stock.strands['primer'].segs[-1].top[-20:]
    scene = Scene()
    scene.strand('bridge window', [Segment('template window', handle, inferred=True)],
                 label='INFERRED copied Bridge-2 window')
    scene.anneal('tag primer',[Segment('primer 3′ footprint',footprint)],to='bridge window',
                 pair=('primer 3′ footprint','template window'))
    return scene



def genomic_ssdna(label):
    """Selected single strand with terminal windows for the six-base splints."""
    view = Scene()
    view.strand('genomic ssDNA', (
        Segment('Genomic 5′ window', 'N' * 6, placeholder=True),
        Segment('Unassigned genomic interior', 'X' * 24, placeholder=True),
        Segment('Genomic 3′ window', 'N' * 6, placeholder=True),
    ), label=label, mod5='p')
    return view


def double_ligated_reference(genomic, left_adapter, right_adapter):
    """Trace the recovered strand and the compatible bridge members through both seals."""
    first_bridge = right_adapter.strands['up'].segs
    second_bridge = left_adapter.strands['up'].segs[0]
    left = Segment('Bridge-2 donor', second_bridge.top, inferred=True)
    view = Scene()
    view.strand('bridge-tagged DNA', (
        left, *genomic, *first_bridge,
    ), label='INFERRED — ssDNA with both bridges sealed', mod3='NH2')
    view.junction('bridge-tagged DNA', 'Bridge-2 donor', genomic[0].name,
                  'Bridge-2 3′ OH to genomic 5′ P')
    view.junction('bridge-tagged DNA', genomic[-1].name, first_bridge[0].name,
                  'Genomic 3′ OH to Bridge-1 5′ P')
    for strand_name, adapter_state, joined_region in (
        ('Bridge-1-down', right_adapter, first_bridge[0]),
        ('Bridge-2-down', left_adapter, left),
    ):
        auxiliary = adapter_state.strands['down']
        view.anneal(strand_name, auxiliary.segs, to='bridge-tagged DNA',
                    pair=('paired core', joined_region.name), mod3=auxiliary.mod3,
                    label='INFERRED complementary six-base splint member')
    view.note('bridge-tagged DNA', 'Terminal bases and the occupied splint members remain unassigned.')
    return view


PAGE_FILE = 'nail-seq.html'


def render_page():
    from page import head
    from protocol_views import SequencingReadout, render_annotations

    graph = protocol_graph().require_publishable()
    title = 'NAIL-seq — BrdU and EdU sequencing libraries'
    start = graph.materials['brdu_bound']
    route = Workflow(MolecularState('Single-stranded BrdU DNA retained on antibody beads',
                                    tuple(start.state.rows())), track_graph=False)
    for key, label, caption in (
        ('brdu_ligate_product', 'Attach bridges to opposite ends of the retained strand',
         'Each bridge brings a random six-base splint that pairs with the strand end, so the '
         'phosphorylated Bridge-1 core joins the 3′ end and the Bridge-2 3′ OH joins the 5′ end.'),
        ('brdu_library', 'Copy the bridge-tagged insert into an Illumina library',
         'P5-I5 primes on the Bridge-1 tail. P7-I7-Index primes on the copied Bridge-2 and adds '
         'the sample index.'),
    ):
        output = graph.materials[key]
        route.react(label, output.state.rows(), name=label, note=caption)
    readout = SequencingReadout(
        'brdu_library',
        note='Shown for the BrdU fraction; the EdU library has the same structure. Read 1 begins '
             'with the 17-base random molecular barcode and the Bridge-1 core, then the genomic '
             'sequence at the captured strand’s 3′ end. Read 2 begins at the strand’s 5′ end. The '
             'pipeline stitches the mates, trims the bridges and collapses duplicates on the RMB. '
             'Library assembly and sequencing primers are inferred from the Table S4 orders. The '
             'archive records for BrdU (SRR14585513) and EdU (SRR14585512) store paired 150-base '
             'reads on HiSeq 2500.',
        caption='INFERRED — BrdU library assembled from the Table S4 orders, with TruSeq-compatible read sites',
    )
    return '\n'.join((
        head(title),
        f'<main class="wrap" data-protocol-complete="true" '
        f'data-check-reaction-output-sequence="true"><h1>{title}</h1>',
        '<p><a href="01_nail-seq.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<p>The BrdU and EdU fractions are separate libraries from the same sequentially labeled '
        'cell preparation. Each fraction carries genomic fragments selected before library construction.</p>',
        '<h2>From BrdU-enriched single-stranded DNA to the final library</h2>',
        '<p>The EdU preparation starts with the supernatant of the BrdU capture. It uses '
        'streptavidin selection and the same bridge-to-library chemistry.</p>',
        workflow_panel(route),
        '<details><summary>Full anti-BrdU fraction preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'brdu_library')),
        '</details>',
        '<details><summary>EdU fraction from the BrdU-capture supernatant</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'edu_library')),
        '</details>',
        '<details><summary>Primer contacts on the bridge-tagged copies</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        readout.render(graph),
        '</main>',
    ))


def protocol_graph():
    b=B('NAIL-seq published sequential EdU/BrdU K562 preparation',AUTHORITY,'Source cultured K562 cells; whole upstream cell-culture preparation outside graph');g=b.g
    b.op('arrest','Source5uMpalbociclib36h G1 arrest',S.GENERIC,(b.cond('arrest_conditions','SourceK5625uMpalbociclib36h'),))
    b.clean('release_wash','Source prewarmedRPMI1640wash and2.5h freshmedium release')
    pulse_source = 'Published NAIL-seq Methods: cell culture, synchronization and thymidine-analog incorporation'
    b.op('edu_pulse', 'Incorporate EdU into nascent DNA during the first cellular pulse',
         S.CHEMICAL_CONVERSION,
         (b.stock('edu', 'Source supplied EdU nucleoside, 10 µM', K.MOLECULAR, R.STRUCTURAL),
          b.cond('edu_conditions', 'Source 15 min EdU pulse')),
         product='Cells with an EdU-labeled nascent DNA population',
         reason='The cells incorporate the supplied nucleoside after intracellular metabolism. '
                'Intracellular nucleotide pools and genomic positions are unassigned.')
    b.clean('between_labels', 'Wash with prewarmed RPMI1640 between the two pulses')
    b.op('brdu_pulse', 'Incorporate BrdU into nascent DNA during the second cellular pulse',
         S.CHEMICAL_CONVERSION,
         (b.stock('brdu', 'Source supplied BrdU nucleoside, 50 µM', K.MOLECULAR, R.STRUCTURAL),
          b.cond('brdu_conditions', 'Source 15 min BrdU pulse')),
         product='Cells with sequentially EdU- and BrdU-labeled nascent DNA populations',
         reason='The prior EdU mark stays in the preparation. The range of genomic positions '
                'and occupancy for both labels remain unassigned.')
    g.declare_reviewed_scope(('source', 'arrest_conditions', 'arrest', 'release_wash_condition',
                              'release_wash', 'edu', 'edu_conditions', 'edu_pulse',
                              'between_labels_condition', 'between_labels',
                              'brdu', 'brdu_conditions', 'brdu_pulse'), pulse_source)
    b.clean('harvest','Source harvest/PBSwash')
    b.op('extract','Source gDNA extraction with ProteinaseK perref70',S.EXTRACTION,(b.stock('proteinasek','SourceProteinaseK',K.CATALYST,R.CATALYST),b.cond('extraction_conditions','Proteinase K digestion conditions; not reported in the article or in ref. 70')))
    b.op('click_fragment','Source Click25C1h, copper hydrolyzesgDNA to~200–400bp',S.CHEMICAL_CONVERSION,
        (b.stock('biotin_peg_azide','Source100uMbiotinPEGazide molecular label',K.MOLECULAR,R.STRUCTURAL),b.stock('click_copper','Source2mMCuSO4',K.CATALYST,R.CATALYST),b.cond('click_conditions','Source4mMTHPTA/10mMsodiumascorbate;25C1h')),
        product='Source biotinEdU/BrdU/unlabelled fragmentedgDNA classes, free label and residual chemical stocks; length/end distributions unassembled, not purelabelpartition')
    b.clean('precipitate','Source DNA precipitation after Click reaction')
    b.op('denature','Source95C5min DNA denaturation',S.THERMAL_TREATMENT,(b.cond('denature_conditions','95C5min'),))
    kinase_stock=g.input('pnk_stock','Actual prepared source kinase reaction stock; exact source donor/formulation unassembled',K.MOLECULAR)
    kinase=g.product('pnk_enzyme','T4PNK component of same prepared stock',K.CATALYST)
    kinase_rest=g.product('pnk_rest','Other components of same source kinase stock; donor identity/quantity unassembled',K.MOLECULAR)
    g.react('pnk_components','Represent components of same actual source kinase stock, no duplicate fresh additions',S.GENERIC,((kinase_stock,R.TEMPLATE),),(kinase,kinase_rest),changes_molecule=False)
    b.op('pnk','Phosphorylate the denatured DNA with T4 PNK',S.PHOSPHORYLATION,((kinase,R.CATALYST),(kinase_rest,R.STRUCTURAL),b.cond('pnk_conditions','37C30min')),
        product='Source phosphorylated5P candidateDNA plus incompletelytreated DNA and remaining stocks; not quantitativeconversion')
    g.declare_reviewed_scope(
        ('harvest_condition', 'harvest', 'proteinasek', 'extraction_conditions', 'extract', 'biotin_peg_azide',
         'click_copper', 'click_conditions', 'click_fragment', 'precipitate_condition',
         'precipitate', 'denature_conditions', 'denature', 'pnk_stock', 'pnk_components',
         'pnk_conditions', 'pnk'),
        'Published PMC8188667 Methods, NAIL-seq, line 179. The local article specifies '
        'harvest, extraction using Proteinase K, Click fragmentation, precipitation, '
        'denaturation and T4 PNK treatment. Ref. 70 (PEM-seq) gives no extraction recipe; the '
        'PNK buffer and phosphate donor are not reported.',
    )
    brdu_dna = genomic_ssdna('Selected BrdU-bearing ssDNA on Protein G beads')
    brdu = g.product('brdu_bound', 'Anti-BrdU bead-retained fraction', K.MOLECULAR, state=brdu_dna)
    sn = g.product('brdu_supernatant', 'Supernatant from the BrdU capture', K.MOLECULAR)
    g.react('brdu_capture', 'Enrich BrdU DNA with BU1/75 and Protein G beads', S.AFFINITY_CAPTURE,
            ((b.x, R.TEMPLATE), b.stock('brdu_antibody', 'BU1/75 antibody', K.MOLECULAR, R.STRUCTURAL),
             b.stock('protein_g', 'Protein G beads', K.SELECTION, R.SELECTION),
             b.cond('brdu_capture_conditions', '4 h at room temperature')), (brdu, sn))
    b.x = sn
    b.op('supernatant_denature', 'Denature the BrdU-capture supernatant again', S.THERMAL_TREATMENT,
         (b.cond('sn_denaturation', 'Repeat denaturation; exact repeat program unresolved'),))
    edu_dna = genomic_ssdna('Selected biotinylated EdU-bearing ssDNA on C1 beads')
    edu = g.product('edu_bound', 'Streptavidin-retained fraction from the BrdU supernatant',
                    K.MOLECULAR, state=edu_dna)
    flow = g.product('c1_flowthrough', 'Nonretained C1 fraction', K.MOLECULAR)
    g.react('edu_capture', 'Enrich biotinylated EdU DNA on streptavidin C1 beads', S.AFFINITY_CAPTURE,
            ((b.x, R.TEMPLATE), b.stock('c1_beads', 'Streptavidin C1 beads', K.SELECTION, R.SELECTION),
             b.cond('edu_capture_conditions', '4 h at room temperature')), (edu, flow))
    g.mark_terminal(Terminal(flow.id, Disposition.UNRESOLVED, 'Later fate of the nonretained fraction is unresolved.'))
    for name,start in [('brdu',brdu),('edu',edu)]:
        b.x=start
        bridges=tuple(b.stock(name+'_bridge'+str(i),'SourceBridgeAdapter'+str(i)+'1uM wholeduplex stock',K.ADAPTER,R.STRUCTURAL,state=adapter(i),chemical_state={'source_orderings':tuple(SOURCE_ORDERINGS['Bridge Adapter-'+str(i)+'-'+end]for end in ['up','down'])})for i in (1,2))
        right, left = (stock.state for stock, _ in bridges)
        geometry=AdapterLigationGeometry.known('splinted',start.state,right,left,statement='Partial source-owned adapter interfaces only: Bridge1up5P and unmodified Bridge2up3OH with adjacent N6splints. Known3NH2blocks retained. The paired splint sequences and actual occupied junctions remain unresolved.')
        b.op(name+'_ligate', 'INFERRED — representative strand sealed to both bridges',
             S.LIGATION, bridges + (b.stock(name+'_ligase', 'Source 1600 U T4 DNA ligase',
                                           K.CATALYST, R.CATALYST),
                                    b.cond(name+'_ligation_conditions',
                                           'Simultaneous on-bead ligation at room temperature for at '
                                           'least 4 h, with 15% PEG 8000 and 1 µM of each bridge')),
             geometry=geometry, state=double_ligated_reference(
                 start.state.strands['genomic ssDNA'].segs, left, right))
        b.clean(name+'_wash','Source carefullywashligatedDNA')
        stock=g.input(name+'_tagging_stock','ActualsourceP5/P7taggingpreparation perref70; whole chemistry/formulationunassembled',K.MOLECULAR)
        forward_state = primer(P5_I5)
        forward = Construct(forward_state.strands['primer'].segs, name='Source P5-I5 primer')
        f = g.product(name+'_p5', 'Source fixed P5-I5 primer component of the same preparation',
                      K.OLIGO, state=forward_state, chemical_state=forward, source=TAG_SOURCE)
        r=g.product(name+'_p7','SourceP7-I7N6primer component fromsamepreparation',K.OLIGO,state=primer(P7_I7),chemical_state={'source_ordering':SOURCE_ORDERINGS['P7-I7-Index']})
        rest=g.product(name+'_tagging_rest','Other components ofsametaggingstock; internalidentitiesunassembled',K.MOLECULAR)
        enzyme=g.product(name+'_tagging_polymerase','Polymerase component; study-specific identity unassigned',K.CATALYST)
        g.react(name+'_tagging_components','Samepreparedstockcomponents, not freshduplicateprimers',S.GENERIC,((stock,R.TEMPLATE),),(f,r,rest,enzyme),changes_molecule=False)
        g.annotate(DetailView(
            b.x.id, 'INFERRED — P7 on copied Bridge-2',
            'The first P5-I5 copy ends in the complement of Bridge-2 up. The 3′ 20 bases of '
            'P7-I7-Index pair there, leaving CAC, the six-base index and P7 as a 5′ flap.',
            state=copied_bridge_two_footprint(b.x.state, r.state),
        ))
        amplicon = Scene.duplex(list(library_construct()),
                                label='INFERRED — NAIL library assembled from the Table S4 orders')
        amplification = deepcopy(amplicon)
        amplification.strand('parental DNA', [
            Segment('Bridge-tagged parental ssDNA', '[bridge-tagged DNA]', placeholder=True),
        ], label='Parental template class in the amplification mixture')
        geometry = StrandPCRGeometry(
            b.x.state,
            (PCRStrandContact('bridge-tagged DNA', f.id, forward, 20),),
            'P5-I5 pairs over 20 bases with the Bridge-1 tail of the captured strand. P7-I7-Index '
            'pairs with the copied Bridge-2 on the first daughter (detail view). The study cycle '
            'count is not reported.',
        )
        b.op(name+'_tag','INFERRED — amplify the washed bridge-tagged DNA with P5-I5 and P7-I7',
             S.PCR,((f,R.STRUCTURAL),(r,R.STRUCTURAL),(rest,R.STRUCTURAL),(enzyme,R.CATALYST)),
             geometry=geometry, state=amplification)
        lib = g.product(name + '_library', 'Selected ' + name + ' NAIL library duplex class',
                        K.LIBRARY, state=amplicon, inferred=True)
        run_source = 'Published NAIL-seq Methods, library preparation of labeled ssDNA, line 183'
        platform = g.input(name + '_hiseq', 'Illumina HiSeq, model unassigned', K.CONDITION,
                           source=run_source)
        g.react(name + '_load', 'Submit the amplified library to HiSeq', S.GENERIC,
                ((b.x, R.TEMPLATE), (platform, R.CONDITION)), (lib,), changes_molecule=False,
                source=run_source, reason='The library view shows the selected amplicon class. '
                'No post-PCR separation or parental template recovery is assigned.')
        g.declare_reviewed_scope((platform.id, name + '_load', lib.id), run_source)
        g.declare_reviewed_scope(
            (name + '_bridge1', name + '_bridge2', name + '_ligate', name + '_ligase',
             name + '_ligation_conditions', name + '_wash', name + '_wash_condition',
             name + '_tag', name + '_tagging_stock', name + '_tagging_components'),
            'Published PMC8188667 Methods line 183 and Additional File 5 Table S4, '
            'whole modified bridge orders and P5-I5/P7-I7 rows. The delegated tagging '
            'recipe and native occupied junctions stay open.',
        )
        sample, run = PAIRED_ARCHIVES[name]
        from seqprimers import TRUSEQ
        g.sequence(lib, SequencingPlan(
            library=library_construct(),
            primers=(TRUSEQ['R1'], TRUSEQ['I1'], TRUSEQ['R2']),
            acquired_roles=('Read 1', 'Read 2'),
            unassigned_roles=('Index 1 (i7)',),
            deposited_reads=(DepositedReadLayout(
                run, (('Read 1', 150), ('Read 2', 150)),
                f'https://www.ncbi.nlm.nih.gov/sra/{run}',
            ),),
            read_lengths={'Read 1': 150, 'Read 2': 150},
            read_uses={'Read 1': 'extract_then_include', 'Read 2': 'include'},
            limitation='The Methods report 2 × 150 HiSeq reads, stitching with PEAR, custom bridge '
                       'trimming and RMB deduplication. The i7 index read and the study indexes are '
                       'not reported. TruSeq-compatible sequencing primers are inferred from the '
                       f'assembled ends. Example {sample} / {run} stores 150/150 on HiSeq 2500.',
        ))
    g.declare_reviewed_scope(
        ('brdu_capture', 'brdu_antibody', 'protein_g', 'brdu_capture_conditions',
         'supernatant_denature', 'sn_denaturation', 'edu_capture', 'c1_beads',
         'edu_capture_conditions'),
        'Published PMC8188667 Methods line 181, BrdU capture followed by EdU recovery '
        'from the re-denatured BrdU supernatant.',
    )
    g.add_source_item(SourceItem(
        'unassembled', 'Delegated extraction, historical stocks and native bridge-to-library geometry',
        'Reviewed 2026-12-20: NAIL Methods lines 179–183 and 217, Additional file 5 Table S4 and '
        'the delegated original, ' + REF70 + '. Ref. 70 gives no extraction recipe, so the '
        'Proteinase K step stays as reported; the PNK buffer is unreported. Table S4 fixes the '
        'bridge junctions: each N6 splint pairs with six genomic bases beside the phosphorylated '
        'Bridge-1 core or the Bridge-2 3′ OH. P5-I5 pairs over 20 bases with the Bridge-1 tail, '
        'and P7-I7-Index pairs over 20 bases with the copied Bridge-2. Ref. 70 uses a short '
        'nested PCR before P5/P7 tagging. The NAIL orders already carry full P5 and P7, and the '
        'sibling EdU-seq-HU Methods report a single 13-cycle tagging PCR. The assembled ends '
        'are TruSeq-compatible, so the read primers are drawn as inferred standard Illumina chemistry.',
    ))
    g.cover_source_item(SourceCoverage('unassembled', 'modelled', 'brdu_library'))
    return g

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('Click occurs on extractedDNA',g.steps['click_fragment'].inputs[0].material,'extract_product')
    c('No invented sonication stage','sonicate' in g.steps,False)
    c('PNK follows clickedprecipitatedDNA',g.steps['pnk'].inputs[0].material,'denature_product')
    c('Secondcapture usesactualfirstsupernatant',g.steps['supernatant_denature'].inputs[0].material,'brdu_supernatant')
    c('BrdUligation usesitsboundfraction',g.steps['brdu_ligate'].inputs[0].material,'brdu_bound')
    c('EdUligation usesactualC1boundfraction',g.steps['edu_ligate'].inputs[0].material,'edu_bound')
    c('No physical EminusB pool',any(s.kind==S.POOL for s in g.steps.values()),False)
    c('Two distinct library endpoints',set(g.sequencing),{'brdu_library','edu_library'})
    c('PrintedP5 has no variableindex','N' in P5_I5,False)
    c('PrintedP7indexwindow exactly6',P7_I7.count('N'),6)
    c('Bridge1has3primeblockbothstrands',sum(bool(s.mod3=='NH2')for s in adapter(1).strands.values()),2)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'s13059-021-02390-3_supp_13059_2021_2390_MOESM5_ESM.xlsx.txt'
    if have(c,Source(p,'https://doi.org/10.1186/s13059-021-02390-3')):
        t=''.join(p.read_text().split())
        for name,order in SOURCE_ORDERINGS.items():c('Original modifiedwholeordering '+name,''.join(order.split()) in t,True)
    c('Every authoritative source item is accounted for', g.publication_problems(), [])
    lib = library_construct()
    from seqprimers import locate
    c('Read 1 starts in the Bridge-1 RMB', locate(lib, g.sequencing['brdu_library'].primers[0]).reads_from,
      'Bridge-1 RMB (copy)')
    c('Publishable page carries the graph-complete marker', 'data-protocol-complete="true"' in render_page(), True)
    c.report()
if __name__=='__main__':selftest()
