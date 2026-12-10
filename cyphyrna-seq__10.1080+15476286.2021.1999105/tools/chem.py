"""Protocol-owned selected chemical classes; incomplete source-qualified graph."""
from dataclasses import dataclass
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, revcomp, feature, workflow_panel
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,DetailView,SourceItem,SequencingPlan,Terminal,Disposition
from illumina import TRUSEQ_READ1
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from adapter_ligation import AdapterLigationGeometry

PAGE_FILE = 'cyphyrna-seq.html'

def scene(name,text):
    sc=Scene();sc.strand(name,[Segment(name,text,placeholder=True)]);return sc

def clean(g,key,x,label,*,state=None,kind=K.MOLECULAR):
    condition=g.input(key+'_condition',label,K.CONDITION)
    kept=g.product(key+'_kept','Source recovered material; no perfect purity or quantitative partition assumed',kind,state=state)
    waste=g.product(key+'_waste','Actually separated cleanup fractions with unquantified molecular carryover',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(condition,R.CONDITION)),(kept,waste));g.discard(waste,'Source physical separation, not perfect molecular classification.');return kept

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source mixture',catalyst=False,product=None,state=None,chemical_state=None):
    stock=g.input(key+'_reagent',reagent,K.CATALYST if catalyst else K.CONDITION)
    y=g.product(key+'_product',product or label+'; all physical reaction companions retained until separation',K.MOLECULAR,state=state,chemical_state=chemical_state)
    kwargs={}
    if kind==S.MAGIC:kwargs['reason']='Source operation established; exact internal chemistry/geometry not assembled from unreviewed historical originals.'
    if kind in (S.LIGATION,S.PROXIMITY_LIGATION):kwargs['geometry']=AdapterLigationGeometry('unavailable','unavailable',(scene('unassembled','[source-known ligation; full substrate/end geometry unassembled]'),),'Unreviewed geometry; not a claim of unavailable disclosure.')
    inputs=[(x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.CONDITION)]
    if kind in {S.DIGESTION,S.END_REPAIR,S.EXTENSION,S.TAILING,S.PROXIMITY_LIGATION} and not catalyst:
        enzyme=g.input(key+'_enzyme','Explicit catalytic component of source mixture: '+reagent,K.CATALYST);inputs.append((enzyme,R.CATALYST))
    if kind==S.LIGATION:
        adapter=g.input(key+'_adapter','Source ligating molecular adapter; exact historical oligo/end inventory unassembled',K.ADAPTER,state=scene(key+'_adapter','[source adapter geometry unassembled]'));inputs.append((adapter,R.STRUCTURAL))
    g.react(key,label,kind,inputs,(y,),**kwargs);return y

def qc_split(g,key,x,label):
    assay = g.product(key + '_assay', 'Physically separate source analytical aliquot',
                      K.QC, state=x.state)
    kept = g.product(key + '_retained', 'Unassayed retained preparation for downstream library work',
                     K.MOLECULAR, state=x.state)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(assay,kept));g.mark_terminal(Terminal(assay.id,Disposition.QC,'Source analytical aliquot never feeds retained library.'));return kept
from dataclasses import replace
from illumina import TRUSEQ_SMALL_RNA_RA3,TRUSEQ_SMALL_RNA_RA5,P5,P7
SOURCE='PublishedVORPMC8782182 Fig1/overview87–119, Methods185–247; publishedSupplementaryDOCX TableS5 originalXMLcells independentlyread inclmodifications. DOI10.1080/15476286.2021.1999105.'
@dataclass(frozen=True)
class FirstAdapter:
    umi:str='NNNNNNNN'
    activation:str='P'
    def __post_init__(self):
        if len(self.umi)!=8 or set(self.umi)-set('ACGTN') or self.activation not in {'P','rApp','ligated'}:raise ValueError('Source8ntUMIandexplicitadapteractivationrequired')
    @property
    def sequence(self):return 'TCAGATCG'+self.umi+TRUSEQ_SMALL_RNA_RA3
    def adenylate(self):
        if self.activation!='P':raise ValueError('Sourceadenylationrequires5phosphateadapter')
        return replace(self,activation='rApp')
    def scene(self):
        sc=Scene();sc.strand('first_adapter',[Segment('prefix','TCAGATCG'),Segment('umi',self.umi,placeholder='N' in self.umi,feature=feature('cyphyrna.umi','umi','unknown')),Segment('ra3',TRUSEQ_SMALL_RNA_RA3)],mod5=self.activation,mod3='Amino-C7');return sc

RT_PRIMER='G'+revcomp(TRUSEQ_SMALL_RNA_RA3)
SECOND_ADAPTER=revcomp(TRUSEQ_SMALL_RNA_RA5)
HAIRPIN='CGACACTGTCGGTACCGACGGGAGAAGTCGGTACCGACAGTGTCGTGGN'

def trna_blocking_geometry():
    """Local annealing and sealed covalent product from the CEW369 order."""
    hairpin = [
        Segment('CEW369 ligating 5′ base', HAIRPIN[:1]),
        Segment('CEW369 hairpin body', HAIRPIN[1:-4]),
        Segment('CEW369 CCA contact', HAIRPIN[-4:-1]),
        Segment('CEW369 degenerate terminal base', HAIRPIN[-1:], placeholder=True),
    ]
    trna = [
        Segment('Mature tRNA body', '[tRNA body]', placeholder=True),
        Segment('tRNA discriminator base', 'N', placeholder=True),
        Segment('tRNA 3′ CCA', 'CCA'),
    ]
    stock = Scene()
    stock.strand('CEW369', hairpin, mod5='phosphate', mod3='phosphate',
                 label='Source CEW369 hairpin, opened for display')
    ready = Scene()
    ready.strand('CEW369', hairpin, mod5='phosphate', mod3='phosphate',
                 label='CEW369 hairpin, opened for display')
    ready.anneal('tRNA', trna, to='CEW369',
                 pair=('tRNA 3′ CCA', 'CEW369 CCA contact'), mod3='OH',
                 label='Selected mature tRNA with a 3′ CCA terminus')
    ready.ligation_end('CEW369', hairpin[0].name, kind='splinted', polarity='5-prime')
    ready.ligation_end('tRNA', trna[-1].name, kind='splinted', polarity='3-prime',
                       owner='substrate')
    ready.note('CEW369', 'The hairpin fold places the two marked ends at a nick. '
               'The terminal N contacts the tRNA discriminator position.')
    sealed = Scene()
    sealed.strand('blocked tRNA', [*trna, *hairpin], mod3='phosphate',
                  label='Representative RNA–DNA covalent product')
    sealed.junction('blocked tRNA', trna[-1].name, hairpin[0].name)
    return stock, AdapterLigationGeometry.known(
        'splinted', ready,
        statement='Supplementary Table S5 and LOTTE-seq Figure 1A establish the '
                  'CEW369 contacts and 3′-OH to 5′-phosphate nick.'), sealed


def rt_binding():
    sc=FirstAdapter(activation='rApp').scene();sc.anneal('rt_primer',[Segment('source_extra_g','G'),Segment('rt_core',revcomp(TRUSEQ_SMALL_RNA_RA3))],to='first_adapter',pair=('rt_core','ra3'));return sc
@dataclass(frozen=True)
class LigatedRNA:
    rna:str
    source_end:str
    adapter:FirstAdapter
    junction_two_p:bool
    def __post_init__(self):
        if not self.rna or set(self.rna)-set('ACGU') or self.source_end not in {'cP','OH'} or self.adapter.activation!='ligated':raise ValueError('ExplicitRNA/sourceendandcovalentlyligatedDNAadapterrequired')
    def tpt1_selected(self):
        if not self.junction_two_p:raise ValueError('SelectedTpt1substratemusthavejunction2phosphate')
        return replace(self,junction_two_p=False)
    def selected_cdna_extension(self):
        # Extension upstream of annealedRA3core; doesnotcopyphysicalAmino-C7block.
        return Construct([Segment('umi_copy',revcomp(self.adapter.umi),placeholder='N' in self.adapter.umi,feature=feature('cyphyrna.umi','umi','unknown')),Segment('prefix_copy',revcomp('TCAGATCG')),Segment('rna_copy',revcomp(self.rna.replace('U','T')))],name='Conditional copiedextension, actualRTprimerbodyseparate')

def ligate_first(rna,end,adapter,enzyme):
    if adapter.activation!='rApp':raise ValueError('Sourcefirstadaptermustbepreadenylated')
    if (end,enzyme) not in {('cP','AtRNL_AA'),('OH','T4RNL2_TKQ')}:raise ValueError('Selectedsourcemolecularend/ligasecontractnotmet')
    return LigatedRNA(rna,end,replace(adapter,activation='ligated'),end=='cP')
@dataclass(frozen=True)
class SpacerPrimer:
    nodes:tuple=(('DNA',SECOND_ADAPTER),('HEG','iSp18'),('DNA','CACTCA'),('HEG','iSp18'),('DNA',RT_PRIMER))
    circular:bool=False
    extended:bool=False
    def __post_init__(self):
        if type(self.circular)is not bool or type(self.extended)is not bool or self.circular and not self.extended or sum(k=='HEG' for k,v in self.nodes)!=2 or any(k not in {'DNA','HEG'} or (k=='DNA' and (not v or set(v)-set('ACGT'))) or (k=='HEG' and v!='iSp18') for k,v in self.nodes):raise ValueError('OrderedsourceDNA/twoactualHEGnodesandconsistentextension/closurestate required')
    def extend(self):
        if self.circular or self.extended:raise ValueError('LinearunextendedsourceprimermustprecedeRT')
        return replace(self,extended=True)
    def close(self):
        if self.circular or not self.extended:raise ValueError('Sourcecircleclosurefollowsextended5Pprimer')
        return replace(self,circular=True)
    def flatten(self):raise ValueError('ActualHEGspacerscannotbeerasedtoordinaryDNA')
    def scene(self):
        sc=Scene();segs=[Segment('node'+str(i),value if kind=='DNA' else '[sourcehexaethyleneglycolspacer]',placeholder=kind!='DNA') for i,(kind,value) in enumerate(self.nodes)]
        if self.extended:segs.append(Segment('cdna','[sourceRNA/adaptor-derivedDNAextension; exactfragmentunassigned]',placeholder=True))
        sc.strand('spacer_primer',segs,mod5='' if self.circular else 'phosphate',label='Sourcecircleopenedfordisplay; actualspacersretained' if self.circular else 'Sourcespacer-containing5phosphateRTprimer');return sc

def oligo(name,seq,mod5='',mod3=''):
    sc=Scene();sc.strand(name,[Segment(name,seq)],mod5=mod5,mod3=mod3);return sc

def primer(which):
    if which=='f':return oligo('forward',P5+TRUSEQ_SMALL_RNA_RA5[:-5])
    if which!='r':raise ValueError('SourcePCRf/rrequired')
    sc=Scene();sc.strand('reverse',[Segment('p7',P7),Segment('index','N'*6,placeholder=True,feature=feature('cyphyrna.i7','sample_index','unknown')),Segment('source_arm','GTGACTGGAGTT'+revcomp(TRUSEQ_SMALL_RNA_RA3))]);return sc

def spikein_primers():
    forward = Segment('CEW317', TRUSEQ_READ1 + 'GTTCAGAGTTCTACAGTCC')
    reverse = (
        Segment('CEW318 fixed 5′ arm', 'GACTGGAGTTCAGACGTGTGCTCTTCCGATCT'),
        Segment('CEW318 barcode', 'N' * 6, placeholder=True,
                feature=feature('cyphyrna.spikein_barcode', 'sample_index', 'unknown')),
        Segment('CEW318 fixed 3′ arm', 'CCTTGGCACCCG'),
    )
    return forward, reverse


def spikein_pcr_contact(circle):
    """CEW317 initiates at the adapter-derived DNA node on the HEG circle."""
    sc = circle.scene()
    forward, _ = spikein_primers()
    template_node = circle.nodes[0][1]
    overlap = max(
        length for length in range(1, len(template_node) + 1)
        if revcomp(forward.top[-length:]) == template_node[-length:]
    )
    bound = Segment('CEW317 3′ footprint', forward.top[-overlap:])
    tail = Segment('CEW317 unpaired 5′ arm', forward.top[:-overlap])
    sc.anneal('CEW317', (tail, bound), 'spacer_primer', pair=(bound.name, 'node0'),
              shift=len(template_node) - overlap, unpaired=(tail.name,))
    sc.note('CEW317', 'The contact is within one DNA node of the circle. '
            'The drawing does not assign polymerase traversal of the HEG spacers.')
    return sc


def graph_for_scope(end='cP',route='linear'):
    if end not in {'cP','OH'} or route not in {'linear','circular_spikein'}:raise ValueError('Actualsourceend/librarybranchrequired')
    g=ProtocolGraph('cyPhyRNA-seq — '+end+'/'+route,authority=SOURCE,representation='published_instance')
    x=g.input('total_rna','SourceTRIzolisolatedtotalRNA; D.vulgarislinear branch or1ugE.colitotalRNAcircularspike-inbranch',K.MOLECULAR,primary=True)
    if route=='circular_spikein':
        spike=g.input('ribozyme_spike','Source1ngself-cleavedPAGEpurified '+('HHR5primefragmentwithterminal2prime3primecyclicphosphate' if end=='cP' else 'twister3primefragmentwith5primeOH')+'; actualfragmentsequenceunassigned',K.MOLECULAR)
        mixture=g.product('spiked_total_rna','SourceE.colitotalRNAplusindependentpurifiedribozymeRNAfragmentbeforeend-enrichment',K.MOLECULAR)
        g.react('spike_pool','Source1ngribozymefragmentaddedto1ugE.colitotalRNA',S.POOL,((x,R.TEMPLATE),(spike,R.TEMPLATE)),(mixture,));x=mixture
    if end=='cP':
        cond=g.input('peg_salt','Source5%PEG8000/0.5MNaCl,minus20C30min,10000g4C30min',K.SELECTION);small=g.product('short_rna','SourcecollectedsupernatantenrichedforshortRNA, notperfectrRNAremoval',K.MOLECULAR);large=g.product('large_rna','PhysicallyprecipitatedlargeRNAcompanion, exactfateunassigned',K.MOLECULAR)
        g.react('peg_select','SourcecPbranchlargeRNAprecipitation; retainsupernatant',S.SELECTION,((x,R.TEMPLATE),(cond,R.SELECTION)),(small,large));g.mark_terminal(Terminal(large.id,Disposition.UNRESOLVED,'ActuallargeRNAfractionnotsequencedbyselectedbranch; nolaterfateassumed.'))
        x=clean(g,'short_recover',small,'Source3volEtOHminus20Covernight/17000grecovery/70%EtOHwash')
    else:
        x=op(g,'rpph_xrn1',x,'SourceRppH/Xrn137C15min enrich5OHclasses',S.DIGESTION,reagent='SourceRppHconverts5PPPto5P; Xrn1digests5PRNA',product='Enriched5OH-RNAclasses plusdigestedRNAproducts/remainingclasses untilactualcleanup; noorigin-specificityasserted')
        x=clean(g,'end_cleanup',x,'SourceGeneJETcleanupafterRppH/Xrn1')
    hairpin_stock, blocking_geometry, blocked_trna = trna_blocking_geometry()
    h = g.input('blocking_hairpin', 'CEW369 DNA hairpin with 5′ and 3′ phosphates',
                K.OLIGO, state=hairpin_stock)
    cat = g.input('blocking_ligase', 'T4 DNA ligase', K.CATALYST)
    condition = g.input('blocking_conditions', 'RNase inhibitor; 32 °C for 5 h, '
                        'then 65 °C heat inactivation', K.CONDITION)
    b = g.product('blocked_mix', 'Hairpin-ligated tRNA, unblocked tRNA and other '
                  'reaction companions; selected blocked tRNA shown',
                  K.MOLECULAR, state=blocked_trna)
    blocking_source = 'Supplementary Figure S4 and Table S5; cited LOTTE-seq Figure 1A'
    g.react('trna_block', 'Seal the CEW369 hairpin at the selected mature tRNA 3′ end',
            S.LIGATION, ((x, R.TEMPLATE), (h, R.STRUCTURAL), (cat, R.CATALYST),
                         (condition, R.CONDITION)), (b,), geometry=blocking_geometry,
            source=blocking_source)
    x = clean(g, 'block_cleanup', b, 'Recover RNA after phenol/chloroform and ethanol workup',
              state=blocked_trna)
    g.declare_reviewed_scope(('blocking_hairpin', 'blocking_ligase', 'blocking_conditions',
                              'trna_block', 'block_cleanup', 'block_cleanup_condition'),
                             blocking_source)
    adapter=FirstAdapter();a=g.input('first_adapter','PublishedCEW3165phosphate/Amino-C7DNAadapterwith8N-UMI',K.ADAPTER,state=adapter.scene(),chemical_state=adapter);atp=g.input('adapter_atp','SourceATPforTS2126RNL1preadenylation',K.MOLECULAR);cat=g.input('adapter_adenylase','SourceTS2126RNL1',K.CATALYST);aden=g.product('adenylated_adapter_mix','SourcepreadenylatedrAppDNAadapter plusATP/enzyme/byproducts untilcleanup',K.MOLECULAR,state=adapter.adenylate().scene(),chemical_state=adapter.adenylate())
    g.react('adenylate','Sourceadapterpreadenylation',S.CHEMICAL_CONVERSION,((a,R.TEMPLATE),(atp,R.STRUCTURAL),(cat,R.CATALYST)),(aden,));aden=clean(g,'adenylation_cleanup',aden,'Sourcephenol/chloroformandEtOHadenylatedadapterrecovery')
    cat = g.input('first_ligase', 'Source AtRNL K152A/D726A variant AA' if end == 'cP'
                  else 'Source T4 RNL2 TKQ', K.CATALYST)
    y = g.product('first_ligated', 'RNA carrying the first adapter and UMI, unligated RNA, '
                  'free adapter and other reaction companions', K.MOLECULAR,
                  state=adapted_rna(adapter, junction_phosphate=end == 'cP') if route == 'linear' else None)
    g.react('first_ligation','Source40pmolrAppUMIadapterfirstligation',S.LIGATION,((x,R.TEMPLATE),(aden,R.STRUCTURAL),(cat,R.CATALYST)),(y,),geometry=AdapterLigationGeometry('unavailable','unavailable',(adapter.adenylate().scene(),),'SourceRNAend/ligaseknown; populationfragmentends/junctiongeometryunassembled.'))
    x=y
    if end=='cP':
        nad=g.input('nad','Source10mMNADphosphotransfercofactor; notRNA/DNAsequence',K.MOLECULAR);cat=g.input('tpt1_enzyme','SourceS.cerevisiaeTpt1',K.CATALYST);y=g.product('junction_dephosphorylated','Selectedjunction2phosphateremoved; RNA/DNAadapterbodies/UMI/Amino-C7retained, NADtransferproducts/remnantsstillpresent',K.MOLECULAR,
            state=adapted_rna(adapter, junction_phosphate=False) if route == 'linear' else None)
        g.react('tpt1','SourceTpt1/NAD30C30min afterAtRNLAA',S.CHEMICAL_CONVERSION,((x,R.TEMPLATE),(nad,R.STRUCTURAL),(cat,R.CATALYST)),(y,));x=y
    if route=='linear':p=g.input('rt_primer','PublishedCEW422RTprimer with5Goverhang relativeRA3core',K.OLIGO,state=oligo('rt_primer',RT_PRIMER))
    else:
        pp=SpacerPrimer();p=g.input('spacer_rt_primer','SourcecircularizationRTprimer; mainexplicit5P, SIrowomits5Pnotation, notestablishedcontradiction',K.OLIGO,state=pp.scene(),chemical_state=pp)
    rt = g.input('ssiv', 'Source SuperScript IV at 55 °C for 30 min', K.CATALYST)
    cdna = linear_cdna() if route == 'linear' else None
    mix = g.product('rt_mix', 'cDNA with original RNA/DNA adapter templates, unextended '
                    'primers and remnants before NaOH; full RT extent unassigned',
                    K.MOLECULAR, state=cdna)
    if route == 'linear':
        rt_contact = first_adapter_rt_contact(adapter)
        g.annotate(DetailView(
            x.id, 'INFERRED — CEW422 contact on the retained RNA–DNA ligation product',
            'Supplementary Table S5 orders the adapter and the RT primer. The displayed '
            'primer pairs with the RA3 core after ligation, leaving the primer’s 5′ G free. '
            'The linear cDNA projection retains the primer and copies the UMI and adjacent prefix.',
            state=rt_contact))
    g.react('rt', 'Reverse-transcribe the adapted RNA',
            S.REVERSE_TRANSCRIPTION, ((x,R.TEMPLATE),(p,R.STRUCTURAL),(rt,R.CATALYST)),(mix,))
    x=op(g,'rna_hydrolyze',mix,'Source200mMNaOH95C3minthen200mMHClneutralization',S.CHEMICAL_CONVERSION,reagent='SourceNaOH/HCl',product='cDNAplusRNAhydrolysisproducts, DNAadapter/Amino-C7/fragments/reagentsuntilgel;RNAhydrolysisdoesnoteraseDNAtemplateadapter',state=cdna)
    x=clean(g,'cdna_gel',x,'Source15%denaturingcDNAgelandEtOH' if route=='linear' else 'Source8%denaturingcDNAgelandEtOH',state=cdna)
    if route=='linear':
        adapter_scene = oligo('second_adapter', SECOND_ADAPTER, 'P', 'Amino-C6')
        adapter_scene.ligation_end('second_adapter', 'second_adapter',
                                   kind='single-strand', polarity='5-prime', owner='adapter')
        a=g.input('second_adapter','SourceCEW4325phosphate/Amino-C6DNAadapter',K.ADAPTER,state=adapter_scene)
        cat=g.input('rnl1','SourceT4RNL1/ATP/hexamminecobalt/PEG16C16h',K.CATALYST)
        y=g.product('second_ligated','Representative sealed cDNA with 3′-blocked CEW432; mixture not resolved',K.MOLECULAR,state=linear_pcr_template())
        g.react('second_ligation','INFERRED — Seal CEW432 to the single-stranded cDNA 3′ end',S.LIGATION,
                ((x,R.TEMPLATE),(a,R.STRUCTURAL),(cat,R.CATALYST)),(y,),
                geometry=AdapterLigationGeometry.known(
                    'single-strand', x.state, adapter_scene,
                    statement='Published Methods and Table S5: CEW432 5′ P joins cDNA 3′ OH. '
                              'The terminal cDNA base and insert length are unassigned.'))
        x=y
    else:
        x=op(g,'circularize',x,'SourceTS2126RNL160C2h and80C5mininactivation',reagent='Sourcecircularizationbuffer/ATP/Mn/DTT; exactspacerpolymerasepathunassembled',product='SourcecircularcDNAclasses retainingtwoHEGnodes plusunclosedtemplates/remnants, notordinaryspacer-freeDNAcircle',state=SpacerPrimer().extend().close().scene(),chemical_state=SpacerPrimer().extend().close())
    # Source PCR physically samples preparation; keep the actual unallocated remainder explicit.
    taken=g.product('pcr_input','SourceallocatedreactionaliquotforPCR',K.MOLECULAR,state=x.state,chemical_state=x.chemical_state);remaining=g.product('reaction_remainder','UnallocatedsourceRT/ligation/circlepreparation; laterfateunassigned',K.MOLECULAR);g.react('allocate_pcr','Source5ulsecond-ligationreaction or2.5–5ulcircularspikeinreaction allocatedtoPCR',S.SPLIT,((x,R.TEMPLATE),),(taken,remaining));g.mark_terminal(Terminal(remaining.id,Disposition.UNRESOLVED,'No source storage/discardasserted.'))
    if route=='linear':
        forward = primer('f')
        reverse = primer('r')
        f = g.input('pcr_forward', 'Published CEW116 forward primer', K.OLIGO, state=forward,
                    chemical_state=Construct(forward.strands['forward'].segs, name='CEW116'))
        r = g.input('pcr_reverse', 'Table S5 i7 primer family with an unassigned six-base index',
                    K.OLIGO, state=reverse,
                    chemical_state=Construct(reverse.strands['reverse'].segs, name='i7 family'))
        cat = g.input('phusion', 'Source Phusion PCR', K.CATALYST)
        contacts = StrandPCRGeometry(
            taken.state,
            (PCRStrandContact('ligated cDNA', f.id, f.chemical_state,
                              len(TRUSEQ_SMALL_RNA_RA5[:-5])),),
            'Table S5 supports the CEW116 contact on the actual ligated cDNA. '
            'The indexed primer contact is made on its inferred first copy.',
        )
        first_copy, = contacts.bindings()
        indexed_copy = PrimerExtension(
            first_copy.product(), r.chemical_state, len(RT_PRIMER[1:]),
            'The copied RA3-derived interval supplies the indexed primer’s 3′ contact.',
        )
        duplex = Scene.duplex(indexed_copy.product().segments, label='INFERRED selected indexed duplex')
        amp = g.product('amplified', 'Selected duplex among PCR products and residual material',
                        K.MOLECULAR, state=duplex)
        g.react('pcr', 'INFERRED — copy the selected cDNA and add the six-base sample index', S.PCR,
                ((taken,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(cat,R.CATALYST)), (amp,),
                geometry=contacts)
        g.annotate(DetailView(amp.id, 'INFERRED — i7 primer on the first PCR copy',
                              'Table S5 supports the indexed primer footprint on the copied RA3-derived '
                              'core. The RT primer’s extra 5′ G lies outside this footprint.',
                              state=indexed_copy))
        x = amp
    else:
        forward, reverse = spikein_primers()
        f = g.input('spikein_pcr_forward', 'Table S5 CEW317 partial-adapter primer', K.OLIGO,
                    state=oligo(forward.name, forward.top))
        r_scene = Scene()
        r_scene.strand('CEW318', reverse)
        r = g.input('spikein_pcr_reverse', 'Table S5 CEW318 partial-adapter primer with six-base barcode',
                    K.OLIGO, state=r_scene)
        enzyme = g.input('spikein_polymerase', 'Source spike-in PCR polymerase; formulation unassigned',
                         K.CATALYST)
        spike_amplicons = Scene.duplex(
            [Segment('Source selected spike-in amplicon interval', 'X' * 24, placeholder=True)],
            label='Representative spike-in PCR duplex',
        )
        amp = g.product('amplified', 'Spike-in PCR products and residual templates',
                        K.MOLECULAR, state=spike_amplicons)
        g.react('pcr', 'Amplify circular cDNA with CEW317 and CEW318', S.PCR,
                ((taken, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL), (enzyme, R.CATALYST)),
                (amp,), geometry=PCRGeometry.unavailable(
                    spikein_pcr_contact(taken.chemical_state),
                    reason='CEW317 has a checked contact in the conditional HEG circle. '
                    'CEW318 occupancy, HEG traversal and amplified products remain unresolved.'),
                source='Published Methods line 239 and Supplementary Table S5')
        x = amp
    x=qc_split(g,'agarose_qc',x,'Source3%agarosePCRproductanalysis; analyticalfractionseparatefromproduction')
    x=clean(g,'library_cleanup',x,'SourceQIAquickPCRcleanuporVAHTSbeadslinearlibrary;QIAquickspikeinlibrary',
            state=x.state, kind=K.LIBRARY)
    if route == 'linear':
        g.sequence(x, SequencingPlan(
            acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 150, 'Read 2': 150},
            limitation='Published D. vulgaris HiSeq Methods report 150 bp paired-end. Exact native '
                       'sequencing starts, UMI cycle placement, and index acquisition remain open.',
        ))
        g.declare_reviewed_scope(
            ('first_adapter', 'first_ligation', 'rt', 'rt_primer', 'ssiv',
             'rna_hydrolyze', 'rna_hydrolyze_reagent', 'cdna_gel', 'cdna_gel_condition',
             'second_adapter', 'second_ligation', 'rnl1', 'allocate_pcr',
             'pcr_forward', 'pcr_reverse', 'phusion', 'pcr', 'agarose_qc',
             'library_cleanup', 'library_cleanup_condition', x.id),
            'Published PMC8782182, Library preparation for cyPhyRNA-seq and Table S5 orders. '
            'Local primer geometry is inferred for the selected linear example.',
        )
    else:
        g.sequence(x, SequencingPlan(acquisition='unspecified',
                                     limitation='Published spike-in metadata describe Amplicon-EZ. '
                                                'Native read geometry remains unresolved.'))
    g.add_source_item(SourceItem('pending','Cited Tpt1 and TS2126 originals and historical PCR and sequencing guides','Selectedpublishedarticle/SITableS5supportlocaloperators; completefragment/end/pair/readgeometry,circularHEGtraversal anddirectlinkedoriginals remainunassembled, noabsenceclaim.'))
    return g

SOURCE_OLIGO_EXCEPTIONS={'pcr_reverse': 'Bare source token Index is not expanded by the generic source-text guard. Coordinator independently inspected original published DOCX word/document.xml complete row73 globally (TableS5/table5row46 within table),2026-10-29: exact P7 + Index + GTGACTGGAGTTCCTTGGCACCCGAGAATTCCA; adjacent cell explicitly says Index containing six bases. One primer-family text-match exemption only; actual N6/fixed flanks retained, no absence claim. Local Source/have test checks the whole original row and width.'}

def adapted_rna(adapter, *, junction_phosphate):
    sc = Scene()
    adapter_parts = adapter.scene().strands['first_adapter'].segs
    rna = Segment('RNA-derived template interval', '[RNA]', placeholder=True)
    sc.strand('adapted RNA', (rna, *adapter_parts), mod3='Amino-C7')
    label = '2′ phosphate on terminal RNA' if junction_phosphate else 'RNA–adapter junction'
    sc.junction('adapted RNA', rna.name, adapter_parts[0].name, label)
    return sc


def first_adapter_rt_contact(adapter):
    sc = adapted_rna(adapter, junction_phosphate=False)
    adapter_parts = sc.strands['adapted RNA'].segs
    overhang = Segment('Unpaired primer 5′ G', RT_PRIMER[0])
    contact = Segment('CEW422 paired 3′ tract', RT_PRIMER[1:])
    sc.anneal('CEW422', (overhang, contact), to='adapted RNA',
              pair=(contact.name, adapter_parts[-1].name), unpaired=(overhang.name,))
    return sc


def linear_cdna_segments():
    return [
        Segment('RT primer', RT_PRIMER),
        Segment('copied UMI', 'N' * 8, placeholder=True,
                feature=feature('cyphyrna.umi', 'umi', 'unknown')),
        Segment('copied adapter prefix', revcomp('TCAGATCG')),
        Segment('Variable RNA-derived DNA; span schematic', 'N' * 16, placeholder=True),
    ]


def linear_cdna():
    sc = Scene()
    sc.strand('cDNA', linear_cdna_segments(), label='INFERRED recovered cDNA', mod3='OH')
    sc.ligation_end('cDNA', 'Variable RNA-derived DNA; span schematic', kind='single-strand',
                    polarity='3-prime', owner='substrate')
    return sc


def linear_pcr_template():
    sc = Scene()
    forward_arm = TRUSEQ_SMALL_RNA_RA5[:-5]
    site = revcomp(forward_arm)
    left, matching, right = SECOND_ADAPTER.partition(site)
    if not matching or not left:
        raise ValueError('CEW116 footprint must land within the CEW432 adapter')
    segments = linear_cdna_segments() + [
        Segment('CEW432 preceding interval', left),
        Segment('CEW116 template footprint', site),
    ]
    if right:
        segments.append(Segment('CEW432 trailing interval', right))
    sc.strand('ligated cDNA', segments, label='INFERRED linear cDNA', mod3='Amino-C6')
    sc.junction('ligated cDNA', 'Variable RNA-derived DNA; span schematic', 'CEW432 preceding interval')
    return sc

def protocol_graph():return graph_for_scope()


def render_page():
    from chemdraw import workflow_from_protocol_graph
    from page import head
    from protocol_graph import AnnotationSlot
    from protocol_views import render_annotations
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    start = graph.materials['first_ligated']
    workflow = Workflow(MolecularState('Selected RNA with the eight-base UMI adapter',
                                      tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('junction_dephosphorylated', 'Remove the junction 2′ phosphate',
         'The ligated RNA and eight-base UMI remain joined.'),
        ('cdna_gel_kept', 'Copy the adapted RNA into cDNA',
         'CEW422 pairs with the RA3 core. Its product copies the UMI, adjacent adapter prefix and RNA insert.'),
        ('second_ligated', 'Attach the second adapter to the cDNA 3′ end',
         'The ligated CEW432 interval supplies the CEW116 footprint.'),
        ('library_cleanup_kept', 'Recover the indexed PCR duplex',
         'The first PCR copy supplies the i7 primer site. The selected duplex carries the UMI and six-base sample index.'),
    ):
        state = graph.materials[key]
        workflow.react(title, state.state.rows(), name=title, note=caption)

    plan = graph.sequencing['library_cleanup_kept']
    return '\n'.join((
        head('cyPhyRNA-seq'), '<main class="wrap"><h1>cyPhyRNA-seq</h1>',
        '<p>The linear library below tracks an endogenous <i>D. vulgaris</i> RNA '
        'bearing a 2′,3′-cyclic phosphate before capture.</p>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Paired reads map the RNA-derived insert and support RNA endpoint analysis. '
        'The copied eight-base UMI is used in deduplication. The PCR-derived six-base '
        'sample index is a separate interval.</p>',
        read_spec_table(tuple(read_spec(role, plan.read_lengths[role],
                                       'Paired sequence from the selected RNA-derived library', 'include')
                              for role in plan.acquired_roles), plan.limitation),
        '<h2>From the UMI-tagged RNA to the library</h2>', workflow_panel(workflow),
        '<details><summary>RNA enrichment, primer contacts and library recovery</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library_cleanup_kept')),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details></main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();a=FirstAdapter('ACGTACGT').adenylate();p=ligate_first('ACGU','cP',a,'AtRNL_AA');q=p.tpt1_selected()
    c('AdenylationdoesnotchangeadapterDNAbody',a.sequence,FirstAdapter('ACGTACGT').sequence)
    c('AtRNLAAligationretainsjunction2PuntilTpt1',(p.junction_two_p,q.junction_two_p),(True,False))
    c('UMIidentitysurvivescopying',q.selected_cdna_extension().segments[0].feature.id,FirstAdapter().scene().strands['first_adapter'].segs[1].feature.id)
    c('Tpt1doesnotdeleteRNAorUMI',(q.rna,q.adapter.umi),('ACGU','ACGTACGT'))
    c('RTcopycontainscomplementofRNAandadapterUMIprefix',q.selected_cdna_extension().top(),revcomp('ACGTTCAGATCGACGTACGT'))
    try:ligate_first('ACGU','cP',a,'T4RNL2_TKQ');bad=False
    except ValueError:bad=True
    c('Selected3OHligasecontractdoesnotpretendcPligation',bad,True)
    binding=rt_binding();c('RTprimerbindingconstructedwithrealRA3core','rt_primer' in binding.strands,True)
    circle=SpacerPrimer().extend().close();c('CircularspikeinretainsbothactualHEGnodes',sum(k=='HEG' for k,v in circle.nodes),2)
    try:circle.flatten();bad=False
    except ValueError:bad=True
    c('CannotflattenHEGcircletoordinaryDNA',bad,True)
    g=protocol_graph();h=graph_for_scope('OH');c('5OHcaptureusesend-enrichmentnotPEG','rpph_xrn1' in h.steps and 'peg_select' not in h.steps,True)
    for end in ('cP','OH'):
        spiked=graph_for_scope(end,'circular_spikein')
        c('Independentphysicalspikepoolbefore'+end+'enrichment',(spiked.steps['spike_pool'].kind,{i.material for i in spiked.steps['spike_pool'].inputs},spiked.steps['peg_select' if end=='cP' else 'rpph_xrn1'].inputs[0].material),(S.POOL,{'total_rna','ribozyme_spike'},'spiked_total_rna'))
    c('Linearendogenouslibrarydoesnotinventspikeinput','ribozyme_spike' not in g.materials,True)
    c('SourcepostRTmixtureprecedesRNAhydrolysis',g.steps['rna_hydrolyze'].inputs[0].material,'rt_mix')
    c('SourceunusedPCRreactionremainderunresolved',g.terminals['reaction_remainder'].disposition,Disposition.UNRESOLVED)
    linear_pcr = g.steps['pcr'].geometry
    c('Linear PCR first footprint uses the retained ligated cDNA',
      (linear_pcr.template is g.materials['pcr_input'].state, linear_pcr.contacts[0].primer_id),
      (True, 'pcr_forward'))
    library = g.materials['library_cleanup_kept'].state.strands['top'].segs
    identifiers = {part.feature.role: len(part) for part in library if part.feature}
    c('Selected DNA duplex retains distinct molecular and sample identifiers',
      identifiers, {'umi': 8, 'sample_index': 6})
    src=Source(sources_root()/'cyphyrna-seq__10.1080+15476286.2021.1999105'/'15476286.2021.1999105_supp_KRNB_A_1999105_SM4973_20211015_Supplementary_Data_RNA_Biology_final.docx.txt','get_sources --slugs cyphyrna-seq__10.1080+15476286.2021.1999105; TableS5originalXMLcellsverified')
    if have(c,src,label='publishedoligos'):
        t=''.join(src.path.read_text().split());c('Sourcefirstadapter8NandbothAminoblocks','TCAGATCGNNNNNNNNTGGAATTCTCGGGTGCCAAGG' in t and 'Amino-C7' in t and 'Amino-C6' in t,True)
    original=Source(src.path.with_suffix(''),'get_sources --slugs cyphyrna-seq__10.1080+15476286.2021.1999105; actualpublishedDOCXTableS5/table5row46')
    if have(c,original,label='wholeoriginalprimerfamily'):
        import zipfile,xml.etree.ElementTree as ET
        ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
        with zipfile.ZipFile(original.path) as archive:
            document=ET.fromstring(archive.read('word/document.xml'))
        rows=[]
        spikein_rows = {}
        for row in document.findall('.//w:tr',ns):
            cells=[''.join(t.text or '' for t in cell.findall('.//w:t',ns)) for cell in row.findall('w:tc',ns)]
            if cells and cells[0]=="Illumina 3'-PCR primer":rows.append(cells)
            if cells and cells[0].startswith(('CEW317:', 'CEW318:')):
                spikein_rows[cells[0].split(':', 1)[0]] = cells
        f, r = spikein_primers()
        for key, want in (('CEW317', f.top), ('CEW318', r[0].top + 'Barcode' + r[2].top)):
            row = spikein_rows[key]
            order = ''.join(row[1].replace("5'-", '').replace("-3'", '').split())
            c(key + ' complete Table S5 order', order, want)
        c('CEW318 barcode width supplied by Table S5',
          'Barcode of six bases' in spikein_rows['CEW318'][2], True)
        c('Exactlyonesourceprimerfamilyrow',len(rows),1)
        if rows:
            written=''.join(rows[0][1].replace("5'-",'').replace("-3'",'').split())
            c('WholeoriginalIndexprimerfixedflanksmatchcanonicalsource',written,P7+'Index'+'GTGACTGGAGTT'+revcomp(TRUSEQ_SMALL_RNA_RA3))
            c('Originaladjacentcellestablishessixbaseindex','Index containing six bases' in rows[0][2],True)
    c.report()
if __name__=='__main__':selftest()
