"""Published MAD-DASH study route; incomplete molecular geometry stays explicit."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
import illumina as il
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from protocol_graph import (ProtocolGraph,MaterialKind as K,InputRole as R,
    StepKind as S,SequencingPlan,SourceItem,SourceCoverage,SourceClaim,SourceDiscrepancy,Terminal,Disposition,DetailView,AnnotationSlot)
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer, PrimerExtension

SOURCE='Published2019 DOI10.1093/nar/gkz425 VORPMC6698666 Methods52–62; publishedSupplementalMaterials_v3 Methods1085–1468 and originalTables_v2 workbookTableS1. Supersededpreprintexcluded.'
A3='ACGGGCTAATATTTATCGGTGG'
A5_CORE=il.TRUSEQ_READ1[-25:]
DIVERSITY=('CAGTCG','TGACTC','GCTAGA','ATCGAT')
RT_PRIMER='GCT'+revcomp(A3)
SAMPLE_INDEX='CAAACGC' # Published seven-base Index01 inventory example; no study sample assigned.
INDEX_FEATURE=feature('mad_dash.sample','sample_index','fixed',note='Published TableS1 Index01 component example, not a sample assignment.')

@dataclass(frozen=True)
class ThirdAdapterChemistry:
    sequence:str=A3
    order:str='/5rApp/'+A3+'/3SpC3/'
    order_sources:str=('Roberts et al. 2015 Supplementary Methods oligo table (MAD-DASH ref. 22, the reproduced '
                       'protocol) and Vigneault et al. 2012 Table (BCmiRNA_3prime rApp-adapter) both print '
                       '/5rApp/ACGGGCTAATATTTATCGGTGG/3SpC3/.')
    published_words:str='MAD-DASH SI lines 1135-1145 (prose reproduced from Roberts 2015) say adenylation on the 3prime end and a 3-carbon spacer on the 5prime end.'

@dataclass(frozen=True)
class RNAAdapterInventory:
    dna_alphabet_body:str
    sugar:str='All source rN residues are RNA; DNA alphabet in coordinate view only'
    terminal_chemistry:str='Full end/modification inventory unassembled; no5primeP assumption'

@dataclass(frozen=True)
class SelectedBreak:
    """Caller-selected strand break; no PAM, cleavage coordinate or efficiency prediction."""
    original:str
    cut:int
    inferred:bool=True
    def __post_init__(self):
        if not self.original or set(self.original)-set('ACGT') or type(self.cut)is not int or not 0<self.cut<len(self.original):
            raise ValueError('Explicit DNA and an internal caller-selected cut required')
    @property
    def physical_products(self):return (self.original[:self.cut],self.original[self.cut:])

SMALL_RNA='Small RNA'


def three_prime_adapter_scene():
    sc=Scene()
    sc.strand('A3', [Segment('3′ adapter', A3)], mod5='rApp', mod3='SpC3',
              label='Preadenylated 3′ DNA adapter (predecessor ordering record)')
    sc.ligation_end('A3', '3′ adapter', kind='single-strand', polarity='5-prime', owner='adapter')
    return sc


def three_ligated_scene():
    sc=Scene()
    sc.strand('RNA', [Segment(SMALL_RNA, '[small RNA]', placeholder=True), Segment('3′ adapter', A3)],
              mod3='SpC3', label='Small RNA joined to the 3′ DNA adapter')
    sc.junction('RNA', SMALL_RNA, '3′ adapter', 'RNA–DNA ligation')
    return sc


def _rna(bases):
    return bases.replace('T', 'U')


def primed_scene(*, with_five_prime=False):
    """RT primer annealed to the 3′ adapter, optionally after the 5′ RNA adapter joins."""
    parts = [Segment(SMALL_RNA, '[small RNA]', placeholder=True), Segment('3′ adapter', A3)]
    if with_five_prime:
        parts = [Segment('Shared 5′ RNA adapter arm', _rna(A5_CORE)),
                 Segment('Example variable 3′ end (pool member 1)', _rna(DIVERSITY[0]), inferred=True),
                 *parts]
    sc = Scene()
    sc.strand('RNA', parts, mod3='SpC3',
              label=('5′ RNA adapter, small RNA and 3′ adapter' if with_five_prime
                     else 'Adapter-joined small RNA'))
    sc.anneal('RT primer', [Segment('RT primer 5′ extension', 'GCT'),
                            Segment('RT primer binding core', revcomp(A3))],
              to='RNA', pair=('RT primer binding core', '3′ adapter'),
              label='Published RT primer')
    sc.junction('RNA', SMALL_RNA, '3′ adapter', 'RNA–DNA ligation')
    if with_five_prime:
        sc.junction('RNA', 'Example variable 3′ end (pool member 1)', SMALL_RNA, 'RNA–RNA ligation')
    return sc


def body(name,bases):return Construct([Segment(name,bases)])
def indexed_primer():return Construct([Segment('P7',il.P7),Segment('source Index01',SAMPLE_INDEX,feature=INDEX_FEATURE),Segment('source RT arm',RT_PRIMER)])
def rt_binding():
    sc=Scene();sc.strand('adapter_body',[Segment('source A3 ordering body only',A3)],label='Source DNA ordering body; terminal polarity unresolved')
    sc.anneal('rt',[Segment('source RT5prime extension','GCT'),Segment('source binding core',revcomp(A3))],to='adapter_body',pair=('source binding core','source A3 ordering body only'))
    return sc
def missing_scene(label):
    sc=Scene();sc.strand('population',[Segment('unassembled','['+label+']',placeholder=True)]);return sc
def five_prime_adapter_pool(stocks):
    sc = Scene()
    for stock in stocks:
        sc.strand(stock.id, stock.state.segments, label=stock.id)
    return sc


def first_copy():
    """One PCR1 precursor with the published RT primer at its physical 5′ end."""
    scene = Scene()
    scene.strand("cDNA", [
        Segment("retained RT primer", RT_PRIMER),
        Segment("cDNA extension", "[copied RNA and any upstream adapter tract]",
                placeholder=True),
    ], label="Representative primer-extended cDNA in the PCR1 reaction mixture")
    return scene


def pcr1_copying_reference():
    """Derive two local priming events on a small-RNA library reference."""
    incoming = Construct([
        Segment("Retained RT primer", RT_PRIMER, inferred=True),
        Segment("Copied small-RNA insert", "X" * 24, placeholder=True, inferred=True),
        Segment("Copy of one example adapter's variable arm", revcomp(DIVERSITY[0]), inferred=True),
        Segment("Copy of shared 5′ RNA adapter arm", revcomp(A5_CORE), inferred=True),
    ], name="Conditional extended cDNA")
    first = PrimerExtension(
        incoming, body("Published Reverse PCR primer", il.NEBNEXT_UNIVERSAL_PRIMER), len(A5_CORE),
        "The Reverse PCR primer pairs to the copied shared 5′ adapter arm. "
        "The variable 5′ adapter bases are outside this contact.")
    second = PrimerExtension(
        first.product("Reference copy carrying the RT-primer complement"), indexed_primer(), len(RT_PRIMER),
        "The indexed Forward PCR primer pairs to the RT-primer complement on the copy. "
        "Index01 is an example of primer inventory.")
    return first, second


def operation(g,key,x,label,kind=S.MAGIC,reagent='Source reagents; complete chemistry unassembled'):
    catalytic=kind in {S.DIGESTION,S.DEPROTEINIZATION}
    stock=g.input(key+'_reagent',reagent,K.CATALYST if catalytic else K.CONDITION)
    y=g.product(key+'_product',label+'; original DNA and unremoved companions persist',
                K.MOLECULAR, state=x.state, inferred=x.inferred)
    kw={'reason':'Source operation known; full molecular inventory and product geometry unassembled.'} if kind==S.MAGIC else {}
    g.react(key,label,kind,((x,R.TEMPLATE),(stock,R.CATALYST if catalytic else R.CONDITION)),(y,),**kw);return y
def separate(g,key,x,label):
    cond=g.input(key+'_selection',label,K.SELECTION)
    y=g.product(key+'_kept','Actual source-retained fraction: '+label,K.MOLECULAR,
                state=x.state,inferred=x.inferred)
    waste=g.product(key+'_removed','Actual source-separated fraction; imperfect partition/carryover not predicted',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(cond,R.SELECTION)),(y,waste));g.discard(waste,'Source physical separation only, not quantitative selectivity.');return y
def pcr2_contact_reference():
    """Check the printed primer pair on a selected intact indexed library duplex."""
    template = pcr1_copying_reference()[-1].product("Conditional intact human small-RNA library")
    reverse = il.NEBNEXT_UNIVERSAL_PRIMER
    indexed = indexed_primer()
    return PCRGeometry.exact(
        template,
        PCRPrimer("Table S1 indexed Forward PCR primer", indexed.top(), len(RT_PRIMER), inferred=True),
        PCRPrimer("Table S1 Reverse PCR primer", reverse, len(il.TRUSEQ_READ1), inferred=True),
        statement="PCR2 reuses the same primer species. This view selects one intact indexed "
                  "duplex and leaves the rest of the treated mixture unassigned.")


def pcr(g,key,x,cycles,*,reference=(), duplex_reference=None):
    f=g.input(key+'_f','Published ReversePCRprimer; fresh aliquot of same source species in PCR1/PCR2',K.OLIGO,state=body('source PCR primer',il.NEBNEXT_UNIVERSAL_PRIMER))
    r=g.input(key+'_r','Published ForwardPCRIndex01; same sample index retained in PCR1/PCR2',K.OLIGO,state=indexed_primer())
    mix_source = 'Published Supplemental Methods, First PCR and Second PCR reagent lists'
    mix = g.input(key+'_phusion', 'Phusion High-Fidelity PCR Master Mix for this round',
                  K.MOLECULAR, source=mix_source)
    enzyme = g.product(key+'_polymerase', 'Polymerase in the same Phusion master mix', K.CATALYST)
    nucleotides = g.product(key+'_nucleotides', 'Nucleotides in the same Phusion master mix', K.MOLECULAR)
    buffer = g.product(key+'_buffer', 'Buffer in the same Phusion master mix', K.CONDITION)
    g.react(key+'_mix_inventory', 'Identify the co-present components of this PCR master mix',
            S.GENERIC, ((mix,R.TEMPLATE),), (enzyme,nucleotides,buffer),
            changes_molecule=False, source=mix_source)
    state = None
    if reference:
        for copy in reference:
            g.annotate(DetailView(x.id, "INFERRED — " + copy.primer.name, copy.statement, state=copy.rows()))
        state = Scene.duplex(
            [replace(part, inferred=True) for part in reference[-1].product()],
            label="INFERRED — selected indexed small-RNA library duplex")
    if duplex_reference is not None:
        g.annotate(DetailView(x.id, "INFERRED — PCR2 contacts on an intact library duplex",
                             duplex_reference.statement, state=duplex_reference.rows()))
        state = Scene.duplex(
            [replace(part, inferred=True) for part in duplex_reference.template],
            label="INFERRED — selected indexed small-RNA PCR2 descendant")
    y=g.product(key+'_product','New PCR descendants plus original templates, cleavage remnants, primers and reagents; no physical deletion of non-amplifying fragments',K.MOLECULAR,
                state=state,inferred=state is not None)
    g.react(key,'Source '+str(cycles)+'cycle '+key,S.PCR,
            ((x,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(enzyme,R.CATALYST),
             (nucleotides,R.NUCLEOTIDES),(buffer,R.CONDITION)),(y,),geometry=PCRGeometry.unavailable(
        x.state if x.state is not None else missing_scene('Incoming DNA mixture; full duplex geometry unresolved'),
        reason=('Companion views verify a copying path on a conditional RNA-derived reference. '
                'Actual occupied templates and full reaction products remain unresolved.' if reference else
                'A companion view checks both primer contacts on the selected intact duplex. '
                'Native occupied contacts and reaction populations remain unresolved.' if duplex_reference else
                'Source primer bodies and cycle counts are known; complete binding footprints and duplex products remain unresolved.')))
    return y

def protocol_graph():
    g=ProtocolGraph('MAD-DASH — published brain/multiplex-adapter/bead-cleanup study route',authority=SOURCE,representation='published_instance')
    rna_view = Scene()
    rna_view.strand('RNA', [Segment(SMALL_RNA, '[small RNA]', placeholder=True)], mod3='OH',
                    label='Representative small RNA with a native 3′-OH')
    rna_view.ligation_end('RNA', SMALL_RNA, kind='single-strand', polarity='3-prime', owner='substrate')
    x=g.input('rna','Source50ng purchased human brain totalRNA; all RNA classes retained, no initial size selection',K.MOLECULAR,primary=True,state=rna_view)
    a=g.input('adapter3','Preadenylated 3′ DNA adapter /5rApp/…/3SpC3/',K.ADAPTER,state=three_prime_adapter_scene(),chemical_state=ThirdAdapterChemistry())
    lig=g.input('ligase2','Source truncated T4RNA ligase2; source main25C1h',K.CATALYST)
    y=g.product('three_ligated','3′-ligation mixture: adapter-joined RNAs with free adapter, unligated RNA and reagents',K.MOLECULAR,state=three_ligated_scene())
    g.react('ligate3','Join the preadenylated adapter to the RNA 3′ end',S.LIGATION,((x,R.TEMPLATE),(a,R.STRUCTURAL),(lig,R.CATALYST)),(y,),geometry=AdapterLigationGeometry.known(
        'single-strand', rna_view, a.state,
        statement='The predecessor ordering records of the reproduced protocol print the 3′ adapter body '
                  'with a 5′ adenylate and a 3′ C3 spacer. The 5′-adenylated end joins the RNA 3′-OH; '
                  'the spacer blocks the adapter 3′ end in the later RNA ligase 1 step.'),
        source='MAD-DASH Methods line 56 and Table S1; Roberts et al. 2015 Supplementary Methods oligo table; Vigneault et al. 2012 oligo table')
    g.annotate(SourceDiscrepancy(
        'ligate3', '3′ adapter end chemistry in the supplementary protocol',
        (SourceClaim('MAD-DASH Supplemental Materials v3, General considerations (text lines 1135–1145)',
                     'The 3′ adapter “is adenylated on its 3′ end” and “has a 3-carbon spacer on its 5′ end”.'),
         SourceClaim('Roberts et al. 2015 Supplementary Methods oligo table (MAD-DASH ref. 22); Vigneault et al. 2012 oligo table',
                     'The same adapter body is ordered as /5rApp/ACGGGCTAATATTTATCGGTGG/3SpC3/.')),
        'The model uses the ordering records: 5′ adenylate and 3′ C3 spacer.',
        'Truncated T4 RNA ligase 2 transfers a 5′-adenylated donor to an RNA 3′-OH, and the MAD-DASH '
        'main Methods call the adapter pre-adenylated. The supplementary sentence is reproduced from '
        'Roberts et al. 2015, whose own oligo table prints the opposite terminal assignment.',
        'MAD-DASH Table S1 lists the adapter body without modifications, so the study order itself is '
        'not printed; the shared body and reproduced protocol support the predecessor order.'))
    primer=g.input('rt_primer','Source retained RTprimer, added before5prime ligation',K.OLIGO,state=body('RTprimer',RT_PRIMER))
    primed=g.product('primed','Source adapter/RTprimer annealing mixture; includes free/primed adapter and RNA/reagents, no perfect dimer prevention',K.MOLECULAR,state=primed_scene())
    g.react('anneal_rt','Source main25C1h RTprimer annealing',S.HYBRIDIZATION,((y,R.TEMPLATE),(primer,R.STRUCTURAL)),(primed,))
    adapters=[]
    for i,div in enumerate(DIVERSITY,1):
        seq=A5_CORE+div
        adapters.append(g.input('adapter5_'+str(i),'TableS1RNA5primeadapter'+str(i)+'; terminal diversity is not a barcode/UMI',K.ADAPTER,state=body('Source RNA body, DNA alphabet',seq),chemical_state=RNAAdapterInventory(seq)))
    pool=g.product('adapter5_pool','Source equimolar four-RNA-adapter stock; no preferred member assigned',K.MOLECULAR, state=five_prime_adapter_pool(adapters))
    g.react('pool_adapter5','Source physical four-adapter pool',S.POOL,tuple((a,R.TEMPLATE) for a in adapters),(pool,))
    lig1=g.input('ligase1','Source T4RNAligase1/ATP;adapterstock70C2min thenice before addition',K.CATALYST)
    y=g.product('five_ligated','RNA/adapter ligation mixture includes intended products and adapter dimers, original/failed substrates and reagents',K.MOLECULAR,state=primed_scene(with_five_prime=True))
    g.react('ligate5','Source main25C1h RNA5prime-adapter ligation',S.LIGATION,((primed,R.TEMPLATE),(pool,R.STRUCTURAL),(lig1,R.CATALYST)),(y,),geometry=AdapterLigationGeometry.unavailable(
        'The four pooled RNA donor bodies are known, including their different 3′ regions. '
        'The occupied RNA partners and native sealed junctions remain unassigned.', pool.state))
    used=g.product('rt_input','Source11ul of mainstudy1:2 split proceeds toRT',K.MOLECULAR)
    rest=g.product('ligation_remainder','Other ligation preparation; mainstudy later fate unassigned',K.MOLECULAR)
    g.react('allocate_rt','Source mainstudy ligation allocation; SI26.5to11ul backup recipe not merged',S.SPLIT,((y,R.TEMPLATE),),(used,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Mainstudy fate unassigned; alternateSI explicitly stored backup is not silently imposed.'))
    # The original RTprimer is already inside rt_input; do not add another aliquot.
    rt = g.input("rt_reagent", "Source SuperScript II and RT mix", K.CATALYST)
    x = g.product("rt_product", "First-copy cDNA and carried-through ligation mixture",
                  K.MOLECULAR, state=first_copy())
    g.react("rt", "Extend the retained RT primer on ligated small RNA",
            S.MAGIC, ((used, R.TEMPLATE), (rt, R.CATALYST)), (x,),
            reason="The primer is carried in the existing ligation mixture; full template and primer geometry is unresolved.")
    x=pcr(g,'pcr1',x,4,reference=pcr1_copying_reference())
    x=separate(g,'pre_mad_clean',x,'Source1.8xAMPure cleanup; retain source10ul eluate forMAD-DASH')
    guides=g.input('guide_pool','Source separately IVT-generated four adapter-dimer sgRNAs, normalized/equimolar pooled single-use stocks; whole RNA/scaffold/terminal inventory unassembled',K.MOLECULAR)
    cas=g.input('cas9','Source Cas9 protein binding stock plusNEBuffer3.1/BSA; not SI NEBuffer3/20min variant',K.MOLECULAR)
    rnp=g.product('rnp','Source pre-complexed guide/Cas9 preparation including unbound components',K.CATALYST)
    g.react('precomplex','Source main37C15min Cas9/guide precomplex beforeDNA addition',S.BINDING,((guides,R.TEMPLATE),(cas,R.STRUCTURAL)),(rnp,))
    cut=g.product('cut_mixture','Source conditional Cas9 cleavage products, intact DNA and '
                  'bound/unbound RNP. The view selects one intact small-RNA library duplex.',
                  K.MOLECULAR, state=x.state, inferred=x.inferred)
    g.react('cleave','Source main37C2h treatment of limited-PCR dsDNA',S.DIGESTION,((x,R.TEMPLATE),(rnp,R.CATALYST)),(cut,))
    x=operation(g,'rnase',cut,'Source RNaseA37C15min digests susceptible RNA/guide molecules; fragments remain',S.DIGESTION,'Source RNaseA')
    x=operation(g,'protease',x,'Source ProteinaseK37C15min; protein/peptide remnants remain',S.DEPROTEINIZATION,'Source ProteinaseK')
    x=operation(g,'pk_inactivate',x,'Source95C15min inactivatesProteinaseK before immediatePCR2; no prePCR2 cleanup',S.THERMAL_TREATMENT,'Source heating')
    x=pcr(g,'pcr2',x,11,duplex_reference=pcr2_contact_reference())
    x=separate(g,'first_size',x,'Source0.9x45ulbeads; retain transferred supernatant after magnet, high-MW bead fraction removed')
    x=separate(g,'second_size',x,'Source printed90ulbead addition/1.8xoriginalPCRvolume, wash/elute20ul; no reinterpreted effective ratio')
    keep = g.product('production', 'Library retained for sequencing', K.MOLECULAR,
                     state=x.state, inferred=x.inferred)
    qc = g.product('qc', 'Separate library aliquot for KAPA qPCR', K.QC,
                   state=x.state, inferred=x.inferred)
    g.react('quantify', 'Withdraw the analytical library aliquot',
            S.SPLIT, ((x, R.TEMPLATE),), (keep, qc), changes_molecule=False)
    kit_source = 'KAPA Library Quantification Kit for Illumina, KR0405 v8.17 pp. 2 and 5–7'
    kit = g.input('quant_kit', 'KAPA Illumina quantification kit; study configuration unresolved',
                  K.MOLECULAR, source=kit_source)
    primer_mix = g.product('quant_primer_mix', 'Reference kit quantification primer premix', K.MOLECULAR)
    master_mix = g.product('quant_master_mix', 'Reference kit SYBR FAST qPCR master mix', K.CATALYST,
                           inferred=True, source=kit_source)
    g.react('quant_kit_components', 'Identify the primer premix and master mix of the reference kit',
            S.GENERIC, ((kit, R.TEMPLATE),), (primer_mix, master_mix),
            changes_molecule=False, source=kit_source)
    p5 = g.product('quant_p5', 'P5-targeting quantification primer', K.OLIGO,
                   state=body('KAPA primer 1', il.P5[:20]), inferred=True, source=kit_source)
    p7 = g.product('quant_p7', 'P7-targeting quantification primer', K.OLIGO,
                   state=body('KAPA primer 2', il.P7[:21]), inferred=True, source=kit_source)
    g.react('quant_primer_components', 'Identify the two oligos in the reference premix', S.GENERIC,
            ((primer_mix, R.STRUCTURAL),), (p5, p7), changes_molecule=False, source=kit_source)
    spent = g.product('quant_spent', 'Analytical qPCR products and original assay material', K.QC)
    signal = g.product('quant_sample_signal', 'Sample-well qPCR measurement', K.CONDITION)
    g.react('quant_run', 'Measure the analytical aliquot by KAPA library qPCR', S.PCR,
            ((qc, R.TEMPLATE), (p5, R.STRUCTURAL), (p7, R.STRUCTURAL),
             (master_mix, R.CATALYST)), (spent, signal),
            geometry=PCRGeometry.unavailable(
                qc.state,
                reason='The reagent-family primer contacts are checked on one selected intact duplex. '
                       'The actual study kit edition and occupied assay population remain open.'))
    g.mark_terminal(Terminal(spent.id, Disposition.QC, 'Assay material remains separate from the retained library.'))
    reference = PCRGeometry.exact(
        pcr2_contact_reference().template, PCRPrimer('KAPA primer 2', il.P7[:21]),
        PCRPrimer('KAPA primer 1', il.P5[:20]),
        statement='The named kit publication describes separate DNA standards. Both analytical '
                  'primers land on this representative intact indexed library duplex.')
    g.annotate(DetailView('quant_run', 'INFERRED — KAPA quantification primer contacts',
                          reference.statement, state=reference.rows()))
    calibration_source = 'KAPA KR0405 v8.17 §§3.6–3.9 and 4.4–4.6; study plate layout unassigned'
    standards = g.input('quant_standards', 'Reference DNA Standards 1–6, independent wells',
                        K.MOLECULAR, inferred=True, source=calibration_source)
    assayed = g.product('quant_standards_spent', 'Amplified standard wells and remaining assay material',
                        K.QC, inferred=True)
    curve = g.product('quant_curve', 'Reference standard curve from the DNA standards', K.CONDITION,
                      inferred=True)
    g.react('quant_calibrate', 'INFERRED — amplify independent DNA standards for calibration',
            S.PCR, ((standards, R.TEMPLATE), (master_mix, R.CATALYST),
                    (p5, R.STRUCTURAL), (p7, R.STRUCTURAL)),
            (assayed, curve), source=calibration_source,
            geometry=PCRGeometry.unavailable(
                standards.state, reason='The kit reference describes separate standard wells. '
                'Native standard molecule geometry and the study plate layout remain open.'))
    g.mark_terminal(Terminal(assayed.id,Disposition.QC,'Reference standard wells are outside the library.'))
    concentration = g.product('quant_concentration', 'Library concentration estimated against the reference curve',
                              K.CONDITION, inferred=True)
    g.react('quant_estimate', 'INFERRED — calculate library concentration from the independent measurements',
            S.GENERIC, ((signal,R.CONDITION),(curve,R.CONDITION)), (concentration,),
            changes_molecule=False, source=calibration_source)
    g.declare_reviewed_scope((standards.id,'quant_calibrate','quant_estimate'),calibration_source)
    x = g.product('normalize_product', 'Retained library stock normalized to 5 nM', K.MOLECULAR,
                  state=keep.state, inferred=keep.inferred)
    g.react('normalize', 'Normalize the retained library using the measured concentration',
            S.GENERIC, ((keep, R.TEMPLATE), (concentration, R.CONDITION)), (x,),
            changes_molecule=False)
    g.declare_reviewed_scope(('quantify', 'quant_run', 'normalize'),
                             'Published MAD-DASH Methods, library preparation and sequencing')
    g.declare_reviewed_scope(('quant_kit', 'quant_kit_components', 'quant_primer_mix',
                              'quant_primer_components', 'quant_master_mix'),
                             kit_source)
    load_stock = g.product('selected_pool_aliquot', 'Selected normalized library contribution',
                           K.LIBRARY, state=x.state, inferred=x.inferred)
    remainder = g.product('untransferred_pool_stock', 'Untransferred normalized library stock',
                          K.MOLECULAR, state=x.state, inferred=x.inferred)
    pool_source = 'Published MAD-DASH Methods, quantification and pooling, JATS line 62'
    g.react('allocate_pool_input', 'Select the study-defined aliquot from the normalized stock',
            S.SPLIT, ((x, R.TEMPLATE),), (load_stock, remainder),
            changes_molecule=False, source=pool_source)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                             'Untransferred normalized stock. Downstream fate remains open.'))
    g.declare_reviewed_scope(('allocate_pool_input',), pool_source)
    peers=g.input('other_libraries','Other source independently prepared matching-cohort libraries; exact batch identities unassembled',K.MOLECULAR)
    pooled=g.product('sequencing_pool','Source production library pool; exact full strand/read geometry unresolved',
                     K.LIBRARY, state=load_stock.state, inferred=load_stock.inferred)
    g.react('pool','Source5nMpool:2ul adapter-dimer-depleted versus1ul undepleted library inputs where included; exact batch membership unassigned',S.POOL,((load_stock,R.TEMPLATE),(peers,R.TEMPLATE)),(pooled,))
    g.declare_reviewed_scope(
        ('rt', 'rt_reagent', 'pcr1', 'pcr1_phusion', 'pcr1_f', 'pcr1_r',
         'pcr2', 'pcr2_phusion', 'pcr2_f', 'pcr2_r',
         'first_size', 'first_size_selection', 'second_size', 'second_size_selection',
         'other_libraries', 'pool', 'sequencing_pool'),
        'Published MAD-DASH Methods, PMC6698666 lines 56–66; Supplemental Materials v3 '
        'Reverse Transcription, First PCR, Second PCR and double-sided bead cleanup; Table S1 primers. '
        'This scope covers the named steps and primer inventory. Native contacts, sample assignment '
        'and historical adapter-end geometry remain open.',
    )
    g.declare_reviewed_scope(
        ('rna', 'adapter3', 'ligase2', 'ligate3', 'rt_primer', 'anneal_rt',
         'adapter5_1', 'adapter5_2', 'adapter5_3', 'adapter5_4', 'pool_adapter5',
         'ligase1', 'ligate5', 'allocate_rt'),
        'Published MAD-DASH Methods, PMC6698666 line 56, and Supplemental Materials v3 '
        'adapter discussion and ligation. Table S1 provides the listed oligo bodies. '
        'The conflicting A3 end assignments remain open.',
    )
    g.declare_reviewed_scope(
        ('pcr1_mix_inventory', 'pcr2_mix_inventory', 'pre_mad_clean_selection', 'pre_mad_clean'),
        'Published MAD-DASH Methods and Supplemental Materials v3 First PCR, pre-MAD-DASH bead cleanup, '
        'and Second PCR. The PCR components are carried together in each master mix.',
    )
    g.declare_reviewed_scope(
        ('guide_pool', 'cas9', 'precomplex', 'cleave', 'rnase_reagent', 'rnase',
         'protease_reagent', 'protease', 'pk_inactivate_reagent', 'pk_inactivate'),
        'Published MAD-DASH Methods, PMC6698666 lines 54 and 58. These observations establish '
        'the treatment and handling order for the selected analytical DNA library.',
    )
    import seqprimers as sp
    g.sequence(pooled, SequencingPlan(
        library=pcr2_contact_reference().template,
        primers=(sp.custom('Read 1', 'Standard TruSeq Read 1 primer (inferred)', il.TRUSEQ_READ1,
                           'Illumina Adapter Sequences #1000000002694; standard Illumina chemistry',
                           'The published Reverse PCR primer carries the full TruSeq Read 1 site. '
                           'The study reports standard Illumina protocols; the run primer stock is not named.'),),
        acquired_roles=('Read 1',), read_lengths={'Read 1': 50},
        read_uses={'Read 1': 'include'},
        limitation='Selected bead-cleaned brain library, HiSeq 2500 single-end 50-base reads. '
                   'The separate bead-cleaned plasma library used NextSeq single-end 75-base reads. '
                   'The 7-base PCR sample index and 6-base RNA-adapter diversity interval '
                   'have separate roles. The exact index acquisition and native read contacts remain open.',
    ))
    g.add_source_item(SourceItem('predecessor_adapter_records',
        'Predecessor supplements and adapter-ordering/ligation-end originals',
        'Roberts et al. 2015 NAR (PMC4666382) Methods and Supplementary Methods oligo table; '
        'Vigneault et al. 2012 Curr Protoc Hum Genet (PMC3673877) protocol and oligo table'))
    g.cover_source_item(SourceCoverage('predecessor_adapter_records','modelled','ligate3'))
    g.add_source_item(SourceItem('alon2011_attribution',
        'Alon et al. 2011 Genome Res (PMC3166835), named as the original basis of the Roberts protocol',
        'MAD-DASH Supplemental Materials v3 lines 1104–1107; MAD-DASH main ref. 13'))
    g.cover_source_item(SourceCoverage('alon2011_attribution','not applicable',
        reason='Lineage attribution only. The MAD-DASH supplement states that it reproduces the Roberts '
               '2015 protocol and takes no text from Alon 2011; every reagent and step drawn comes from '
               'MAD-DASH, Roberts 2015 and the Church-lab detailed protocol (Vigneault 2012). The original '
               'was not retrievable (not in PMC Cloud; Europe PMC full text HTTP 500; publisher host '
               'behind a challenge page), so no claim rests on it.'))
    return g

PAGE_FILE = 'mad-dash.html'


def render_page():
    from page import head, info
    from protocol_views import SequencingReadout, assemble_page

    graph = protocol_graph().require_publishable()
    title = 'MAD-DASH — human brain RNA library'
    starting = graph.materials['rna']
    route = Workflow(MolecularState('Small RNA in human brain total RNA',
                                    tuple(starting.state.rows())), track_graph=False)
    for key, label, caption in (
        ('three_ligated', 'Join the preadenylated 3′ adapter to the RNA',
         'Truncated RNA ligase 2 transfers the 5′-adenylated adapter to the RNA 3′-OH. '
         'The 3′ C3 spacer blocks the adapter end in the next ligation.'),
        ('primed', 'Anneal the RT primer to the 3′ adapter',
         'The primer pairs with the adapter before the 5′ ligation, which limits adapter-dimer formation.'),
        ('five_ligated', 'Join one of four 5′ RNA adapters to the RNA 5′ end',
         'The pool members share the Read 1-side arm and differ in their six 3′-terminal bases. '
         'Member 1 is shown as an example.'),
        ('rt_product', 'Extend the RT primer into first-strand cDNA',
         'Reverse transcription copies the insert and the 5′ adapter. The copied tract is drawn as a placeholder.'),
        ('pcr1_product', 'Copy the small-RNA insert and add indexed sequencing handles',
         'Limited PCR creates indexed duplex copies that enter the depletion step.'),
        ('cut_mixture', 'Cleavage disrupts adapter-dimer templates',
         'The drawing follows an intact insert-bearing duplex. Broken adapter dimers can remain '
         'in the reaction and lack a continuous template between the two primer sites.'),
        ('pcr2_product', 'Amplify intact templates after depletion',
         'The same primers copy the surviving full-length templates. Cleaved molecules can remain in the reaction.'),
        ('production', 'Retain the bead-size-selected library',
         'The selected fraction supplies the small-RNA library for sequencing.'),
    ):
        output = graph.materials[key]
        route.react(label, output.state.rows(), name=label, note=caption)
    readout = SequencingReadout(
        'sequencing_pool',
        caption='INFERRED — selected indexed small-RNA library with the TruSeq Read 1 contact',
        note='Bead-cleaned brain library, HiSeq 2500 single-end 50-base reads. Read 1 starts at the '
             'insert after the shared 5′ adapter arm. The 7-base PCR index shown is the Table S1 '
             'Index01 example, without a sample assignment. Index acquisition remains open.',
        after_html=(
            '<p>The analysis counted adapter-dimer reads as reads with zero bases after adapter trimming. '
            'Reads with an insert were analyzed separately. '
            '<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3207685">'
            'Matched multiplex-adapter brain sample</a>.</p>'),
    )
    return assemble_page(graph, (
        head(title),
        f'<main class="wrap" data-protocol-complete="true"><h1>{title}</h1>',
        info('<a href="https://doi.org/10.1093/nar/gkz425">Hardigan et al. (2019)</a>. '
             'Cas9 cleaves adapter-dimer templates between two PCR rounds so that intact '
             'small-RNA library molecules dominate the amplified library.'),
        '<p class="research-notes"><a href="01_mad_dash.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        AnnotationSlot.INTRO,
        '<h2>From small RNA to the retained library</h2>',
        workflow_panel(route),
        '<details><summary>Full small-RNA library preparation and pooling</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'sequencing_pool')),
        '</details>',
        readout,
        '<details><summary>Primer contacts in the production and quantification reactions</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();br=SelectedBreak('ACGTACGT',3)
    c('Selected cleavage conserves all physical bases',''.join(br.physical_products),br.original)
    c('Illustrative selected cut inferred by default',br.inferred,True)
    c.raises('Terminal cuts cannot masquerade as internal breaks',lambda:SelectedBreak('ACGT',0))
    c('RTprimer full binding core derived from source A3',RT_PRIMER[3:],revcomp(A3));rt_binding()
    g=protocol_graph()
    c('PCR1 geometry uses the actual first-copy precursor',
      g.steps['pcr1'].geometry.template is g.materials['rt_product'].state, True)
    c('PCR1 precedes nuclease treatment',g.steps['cleave'].inputs[0].material,'pre_mad_clean_kept')
    c('Guide digestion does not physically remove cleavage products',g.steps['protease'].inputs[0].material,'rnase_product')
    c('PCR2 follows PKinactivation without invented cleanup',g.steps['pcr2'].inputs[0].material,'pk_inactivate_product')
    c('Remainder is not inferred stored from different SI volume branch',g.terminals['ligation_remainder'].disposition,Disposition.UNRESOLVED)
    c('Analytical QC material excluded from production pool',g.steps['normalize'].inputs[0].material,'production')
    c('Both PCR rounds retain the same sample feature',g.materials['pcr1_r'].state.segments[1].feature,g.materials['pcr2_r'].state.segments[1].feature)
    c('Graph is publishable once predecessor adapter records are reviewed',list(g.publication_problems()),[])
    c('3′ adapter is drawn with the predecessor order',(g.materials['adapter3'].state.strands['A3'].mod5,g.materials['adapter3'].state.strands['A3'].mod3),('rApp','SpC3'))
    src=Source(sources_root()/'mad-dash__10.1093+nar+gkz425'/'nar_gkz425_supp_gkz425_supplemental_files_Hardigan-et-al_MAD_DASH_Supplemental_Tables_v2.xlsx.txt','Published TableS1 original workbook strings/rows inspected')
    if have(c,src,label='Published TableS1'):
        t=src.path.read_text();c('Source RT and whole PCR primer bodies retained',all(x in t for x in (RT_PRIMER,il.NEBNEXT_UNIVERSAL_PRIMER,il.P7+SAMPLE_INDEX+RT_PRIMER)),True)
        c('Whole four RNA adapter bodies preserve source rN spelling',all(''.join('r'+b for b in (A5_CORE+d).replace('T','U')) in t for d in DIVERSITY),True)
    c.report()

if __name__=='__main__':selftest()
