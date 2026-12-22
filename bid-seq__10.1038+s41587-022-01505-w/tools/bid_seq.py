"""BID-seq selected RNA-adduct/cDNA-deletion path, not a deletion-rate predictor."""
from dataclasses import dataclass,replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct,Segment,Scene,feature,revcomp,panel,complement_segments,MolecularState,Workflow,workflow_panel
from protocol_model import role
import illumina as il
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_views import assemble_page, SequencingReadout, SourceRead, WorkflowSection
from page import head,info
PAGE_FILE="bid-seq.html"
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan
SOURCE='Dai et al.DOI10.1038/s41587-022-01505-w; published PMC10017504 Methods233–237, Results87–103 and analysis281'
RT_PRIMER=il.TRIM_SEEN_IN_READ1[:21]
RT_PRIMER=revcomp(RT_PRIMER)
NEB_SOURCE = 'NEB E7300S/L Set 1 instruction manual, v5.0 May 2018, p. 18'
PCR_SCOPE = f'Inferred single-index topology from the BID-seq Methods and {NEB_SOURCE}.'
SR_PCR_ARM = il.TRUSEQ_SMALL_RNA_RA5[:-5]
READ1 = sp.custom('Read 1', 'BID RNA5-derived Read 1 footprint', il.TRUSEQ_SMALL_RNA_RA5,
                  'Derived from the published RNA5 adapter and the matching period SR PCR primer',
                  'Compatible 3′ contact. The NovaSeq primer stock order was not identified.')

@dataclass(frozen=True)
class SitePath:
    rna: str
    site: int
    adduct: bool=False
    skipped: bool|None=None
    rna_retained: bool=True
    def __post_init__(self):
        if set(self.rna)-set('ACGU') or not 0<=self.site<len(self.rna) or self.rna[self.site]!='U':raise ValueError('RNA-letter U at explicitly designated Ψ position required')
        if self.skipped and not self.adduct:raise ValueError('selected Ψ-BS deletion path requires adduct; backgrounds are outside this path')
    def treat(self):
        if self.skipped is not None:raise ValueError('treatment precedes copying')
        return replace(self,adduct=True)
    def copy(self,*,skip):
        if self.skipped is not None:raise ValueError('copy once')
        return replace(self,skipped=skip)
    @property
    def first_strand(self):
        if self.skipped is None:raise ValueError('copying has not occurred')
        template=self.rna[:self.site]+self.rna[self.site+1:] if self.skipped else self.rna
        return revcomp(template.replace('U','T'))

def adapter3():
    return Construct([Segment('3′ random window','N'*5,placeholder=True,feature=feature('bid_random_3','inline_barcode','random',note='Random source window; UMI interpretation remains inferred, not supplied by N5 alone')),
      Segment('inline barcode','ATCACG',feature=feature('bid_inline','inline_barcode','fixed')),
      Segment('3′ adapter DNA',il.TRIM_SEEN_IN_READ1[:21])])
def adapter5():
    return Construct([Segment('5′ RNA body',il.TRUSEQ_SMALL_RNA_RA5.replace('T','U')),Segment('5′ random window','N'*5,placeholder=True,feature=feature('bid_random_5','inline_barcode','random',note='Opposite-end random window, distinct from RNA3 adapter window; UMI semantics not asserted'))])
def adapter3_scene():
    sc=Scene();sc.strand('adapter',list(adapter3()),mod5='rApp',mod3='SpC3',label='Free source activated DNA adapter; C3 is a non-nucleotide blocker')
    sc.ligation_end('adapter','3′ random window',kind='single-strand',polarity='5-prime',owner='adapter',text='Source activated5rApp donor; activation AMP released during intended ligation, not part of DNA backbone')
    return sc

RNA_INSERT = 'biological RNA; sites unassigned'


def rna5_ligation_ready():
    sc = Scene()
    sc.strand('RNA5 adapter', list(adapter5()), mod3='OH',
              label='INFERRED — productive RNA5 adapter end')
    sc.ligation_end('RNA5 adapter', '5′ random window', kind='single-strand',
                    polarity='3-prime', owner='adapter', text='Adapter 3′ hydroxyl')
    return sc


def template_reference(*,three=True,five=False):
    """Conditional intact-adapter template class; occupied biological RNA unknown."""
    parts=list(adapter5()) if five else []
    parts.append(role(RNA_INSERT,inferred=True))
    if three:parts.extend(adapter3())
    return Construct(parts,name='INFERRED — source-ended RNA/DNA template reference')


def template_scene(*,five=False,primer=False,five_end=False):
    con = template_reference(five=five)
    sc = Scene()
    sc.strand('template', list(con), mod3='SpC3', mod5='P' if five_end else '',
              label='INFERRED — adapter-bearing template')
    sc.junction('template', RNA_INSERT, '3′ random window', 'RNA–RNA3 adapter junction')
    if five:
        sc.junction('template', '5′ random window', RNA_INSERT, 'RNA5–RNA junction')
    if primer:
        sc.anneal('primer',[Segment('source SR RT primer',RT_PRIMER)],to='template',
                  pair=('source SR RT primer','3′ adapter DNA'),label='Source SR RT primer')
    return sc


def cdna_scene(*,debris=False):
    con=template_reference(five=True);parts=complement_segments(list(con));sc=Scene()
    # The non-nucleotide C3 blocker is not a copied template base.
    if parts[0].top!=RT_PRIMER:raise ValueError('BID expected cDNA must start with actual SR RT primer')
    if {x.feature.id for x in parts if x.feature}!={'bid_random_3','bid_inline','bid_random_5'}:
        raise ValueError('Both source random windows and inline identifier must survive the cDNA reference')
    sc.strand('cdna',parts,label='INFERRED — cDNA reference; exact RNA copy unassigned')
    if debris:
        sc.strand('other',[role('RNA fragments / free primers',inferred=True)],label='Copresent until DNA-column cleanup')
        sc.note('cdna','Reagent proteins remain copresent until cleanup')
    return sc


def pcr_primers():
    sr = Construct((Segment('P5', il.P5, inferred=True),
                    Segment('SR PCR binding arm', SR_PCR_ARM, inferred=True,
                            note='The terminal G–A linkage is phosphorothioate in the vendor order.')),
                   name='NEBNext SR Primer for Illumina')
    indexed = Construct((
        Segment('P7', il.P7, inferred=True),
        Segment('PCR sample index', 'NNNNNN', inferred=True, placeholder=True,
                feature=feature('bid_pcr_index', 'sample_index', 'unknown')),
        Segment('Indexed PCR arm', il.TRUSEQ_READ2, inferred=True,
                note='The terminal C–T linkage is phosphorothioate in the vendor orders.')),
        name='NEBNext single-index primer family')
    return sr, indexed


def pcr_products(template, sr, indexed):
    antisense_cdna = Construct(template.strands['cdna'].segs, name='Selected BID first-strand cDNA')
    forward = PrimerExtension(antisense_cdna, sr, len(SR_PCR_ARM), PCR_SCOPE)
    sense_copy = forward.product('RNA-sense DNA after SR primer extension')
    reverse = PrimerExtension(sense_copy, indexed, len(RT_PRIMER), PCR_SCOPE)
    indexed_copy = reverse.product('Antisense DNA after indexed primer extension')
    full_forward = PrimerExtension(indexed_copy, sr, len(SR_PCR_ARM), PCR_SCOPE)
    library = full_forward.product('BID-seq library, RNA-sense strand above')
    opposing = ''.join(part.top for part in complement_segments(list(library)))
    if opposing.upper() != indexed_copy.top().upper():
        raise ValueError('Reciprocal PCR extensions must have complementary terminal DNA')
    labels = ('P5', 'SR PCR binding arm', 'RNA5 suffix', '5′ random window', 'RNA-derived insert',
              '3′ random window', 'ATCACG', '3′ adapter and read-through arm', 'PCR sample index', 'P7 complement')
    library = Construct(tuple(
        replace(part, name=label, top='XXXX', note='Insert sequence and length vary.')
        if part.is_role_token() else replace(part, name=label)
        for part, label in zip(library, labels, strict=True)), name=library.name)
    return forward, reverse, library


def readout_example():
    """Source model five-mer context, not an actual whole library or rate model."""
    treated=SitePath('AGUGA',2).treat()
    sc=Scene();sc.strand('rna',[Segment('model AG',treated.rna[:2]),Segment('designated Psi','U',note='Ψ-BS in treated example; RNA backbone retained'),Segment('model GA',treated.rna[3:])],label='Source model AGΨGA context')
    sc.mark('rna','designated Psi','Ψ-BS remains in RNA')
    sc.strand('skip',[Segment('selected deletion copy',treated.copy(skip=True).first_strand,inferred=True)],label='INFERRED — one possible cDNA deletion product')
    sc.strand('nondelete',[Segment('selected nondeletion copy',treated.copy(skip=False).first_strand,inferred=True)],label='INFERRED — alternative nondeletion product')
    return sc


class Preparation:
    def __init__(self,g,x,prefix=''):self.g=g;self.x=x;self.prefix=prefix
    def key(self,k):return self.prefix+k
    def material(self,k,label,kind=K.MOLECULAR):
        m=self.g.input(self.key(k),label,kind);return(m,R.SELECTION if kind is K.SELECTION else R.STRUCTURAL)
    def cat(self,k,label):return(self.g.input(self.key(k),label,K.CATALYST),R.CATALYST)
    def cond(self,k,label):return(self.g.input(self.key(k),label,K.CONDITION),R.CONDITION)
    def op(self,k,label,kind,extra=(),chemical_state=None,geometry=None,state=None):
        out=self.g.product(self.key(k)+'_product','Actual '+label+' material; full occupied molecules/recovery/carryover unassembled',K.MOLECULAR,chemical_state=chemical_state,state=state)
        kw={}
        if geometry is not None:kw['geometry']=geometry
        if kind is S.GENERIC:kw['changes_molecule']=False
        self.g.react(self.key(k),label,kind,((self.x,R.TEMPLATE),)+tuple(extra),(out,),**kw);self.x=out
    def clean(self,k,label,extra=(),*,state=None):
        out=self.g.product(self.key(k)+'_kept','Actual retained '+label+' fraction; recovery unassigned',K.MOLECULAR,
                           state=self.x.state if state is None else state);waste=self.g.product(self.key(k)+'_waste','Actual excluded '+label+' workup fractions',K.WASTE)
        self.g.react(self.key(k),label,S.CLEANUP,((self.x,R.TEMPLATE),)+tuple(extra),(out,waste));self.g.discard(waste,'Physical source workup reject; not a guarantee of purity');self.x=out

def pcr_supplies(b):
    g=b.g;k=b.key('pcr_supplies');stock=g.input(k,'Actual PCR aggregate supplies; source does not assign stock packaging/formulation here',K.MOLECULAR)
    enzyme=g.product(k+'_enzyme','Actual DNA polymerase functional component',K.CATALYST);nt=g.product(k+'_nts','Copresent nucleotide component of actual PCR supplies',K.MOLECULAR);buf=g.product(k+'_buffer','Copresent PCR buffer component; exact formulation unassembled',K.CONDITION)
    g.react(k+'_inventory','Copresent actual PCR components; not physical separation or a claimed master-mix factory',S.GENERIC,((stock,R.TEMPLATE),),(enzyme,nt,buf),changes_molecule=False)
    return((enzyme,R.CATALYST),(nt,R.STRUCTURAL),(buf,R.CONDITION))

READOUT_DESCRIPTION = ('The study reports NovaSeq 6000 single-end 100-base sequencing. '
                       'The aligned insert supports pseudouridine deletion calling in the treated library '
                       'and gene abundance in the input. The paper describes adapter trimming, duplicate removal '
                       'and removal of five-base random barcodes from read ends. '
                       'The fixed ATCACG code is part of the 3′ adapter and is reached only if Read 1 '
                       'extends past the insert and the second random window. '
                       'Sample-index members and index-read acquisition are unassigned.')


def protocol_graph():
    g=ProtocolGraph('BID-seq — actual shared preparation and input/treated libraries',authority=SOURCE,representation='published_instance')
    rna=g.input('rna','Actual selected biological-sample poly(A)+ RNA,10–20ng; independent biological replicate/cohort preparations not collapsed into this aliquot',K.MOLECULAR,primary=True)
    b=Preparation(g,rna)
    b.op('fragment','Fragment70°C14min',S.FRAGMENTATION,(b.cond('fragment_buffer','Actual source RNA fragmentation reagent'),))
    b.clean('fragment_cleanup','RNA Clean and Concentrator recovery',(b.material('fragment_column','Actual RNA cleanup materials',K.SELECTION),))
    fragment = role(RNA_INSERT)
    repaired_3p = Scene()
    repaired_3p.strand('RNA', [fragment], mod3='OH',
                       label='Selected 3′-repaired RNA; incoming 5′ state unassigned')
    b.op('end_repair', 'Repair 3′ ends with PNK before ATP addition', S.END_REPAIR,
         (b.cat('pnk_first', 'Actual 3 µl PNK'),
          b.cond('pnk_buffer', 'Actual 3 µl 10× PNK buffer and water to 30 µl')),
         state=repaired_3p)
    repaired = Scene()
    repaired.strand('RNA', repaired_3p.strands['RNA'].segs, mod5='P', mod3='OH',
                    label='Selected 5′-phosphorylated and 3′-repaired RNA')
    b.op('phosphorylate', 'Add fresh PNK and ATP to phosphorylate the 5′ end',
         S.PHOSPHORYLATION, (b.cat('pnk_second', 'Actual fresh 1.5 µl PNK'),
                             b.material('pnk_atp', 'Actual 1.5 µl 10 mM ATP')),
         state=repaired)
    b.clean('end_cleanup', 'RNA cleanup; actual 10 µl eluate',
            (b.material('end_column', 'Actual RNA cleanup materials', K.SELECTION),))
    donor=g.input('rna3_adapter','Actual 1 µl20µM source RNA3 adapter; free DNA stock pattern',K.OLIGO,state=adapter3_scene(),chemical_state={'source_ends':'5rApp activation and non-nucleotide3SpC3 block','source_index':'PrintedATCACG inline barcode; full final library/index architecture unassembled'})
    b.op('rna3_ligation','RNA3 ligation after70°C2min/ice:25°C2h then16°C10h',S.LIGATION,((donor,R.STRUCTURAL),b.cat('rnl2','Actual 2 µlRnl2truncatedKQ'),b.material('rnl2_peg','Actual 7.5µl50% PEG8000'),b.material('rnl2_inhibitor','Actual 1 µlSUPERaseIn'),b.cond('rnl2_buffer','Actual 2.5µl10xligasebuffer;10µlRNA+1µladapter')),geometry=AdapterLigationGeometry.known('single-strand',b.x.state,donor.state,statement='Source activated5rApp donor; source-intended repairedRNA3OH. Whole occupied acceptor, releasedAMP distribution and sealed junction unassembled.'),state=template_scene(five_end=True))
    b.op('deadenylate','Dilute reaction to47µl; add2µldeadenylase30°C30min',S.DIGESTION,(b.cat('deadenylase','Actual 2 µl5prime deadenylase; AMP/byproducts remain copresent until physical cleanup'),), state=b.x.state)
    b.op('recjf_digest','Then1µlRecJf37°C30min',S.DIGESTION,(b.cat('recjf','Actual 1 µlRecJf'),), state=b.x.state)
    b.clean('rna3_cleanup','RNA cleanup; actual9.3µl eluate',(b.material('rna3_column','Actual RNA cleanup materials',K.SELECTION),))
    five=g.input('rna5_adapter','Actual 1.2µl10µM source RNA5 adapter; no undocumented terminal modification assigned',K.OLIGO,state=adapter5(),chemical_state={'polymer':'RNA source ordering includesU; exact free terminal modifications unassigned','meaning':'N5window distinct from opposite-end random window; no automatic UMI assumption'})
    b.op('rna5_ligation','INFERRED — partial end view; source RNA5 ligation after70°C2min/ice;25°C8h',S.LIGATION,((five,R.STRUCTURAL),b.cat('rnl1','Actual 1 µlT4 RNA ligase 1'),b.material('rnl1_atp','Actual 1 µl25 mM ATP'),b.material('rnl1_peg','Actual 10 µl50% PEG8000'),b.cond('rnl1_buffer','Actual 2.5µl10xligasebuffer')),geometry=AdapterLigationGeometry.known(
        'single-strand', b.x.state, rna5_ligation_ready(),
        statement='INFERRED productive donor and acceptor ends on the source RNA5 adapter and PNK-treated RNA.',
    ), state=template_scene(five=True))
    b.clean('rna5_cleanup','RNA cleanup; actual10µl eluate',(b.material('rna5_column','Actual RNA cleanup materials',K.SELECTION),))
    input_rna=g.product('input_rna','Actual 1.5µl of10µl preparedRNA for input library',K.MOLECULAR,state=b.x.state)
    treated=g.product('treated_rna','Actual 8.5µl of10µl preparedRNA for treated library',K.MOLECULAR,state=b.x.state)
    g.react('source_split','Actual shared10µlRNA allocation:1.5µlinput and8.5µltreated',S.SPLIT,((b.x,R.TEMPLATE),),(input_rna,treated))
    for prefix,start in (('input_',input_rna),('treated_',treated)):
        c=Preparation(g,start,prefix)
        if prefix=='treated_':
            c.op('bisulfite','Add45µlfreshBIDBSreagent;70°C3h',S.CHEMICAL_CONVERSION,(c.material('bs_reagent','Actual fresh 2.4MNa2SO3/0.36MNaHSO3 reagent; molecular reactants'),c.cond('bs_conditions','Source70°C3h')),chemical_state={'RNA_selected_site':'Ψ-BS adduct retains RNA residue/backbone; conversion/degradation fractions unassigned'},state=start.state)
            c.clean('bs_capture','Column binding/firstwash',(c.material('bs_binding','Actual75µlwater/270µlRNAbindingbuffer/400µlethanol; column and200µlwash contributions'),))
            c.op('desulfonate','Actual200µlRNA DesulphonationBuffer oncolumn1h roomtemperature',S.CHEMICAL_CONVERSION,(c.material('desulfonation_reagent','Actual source column desulfonation reagent; composition unassembled'),c.cond('desulfonation_condition','Source1h roomtemperature')),chemical_state={'RNA_selected_site':'SourceΨ-BS selected adduct path, RNA not deleted'},state=c.x.state)
            c.clean('bs_cleanup','Two700µlwashes/elute10.5µl',(c.material('bs_wash','Actual source RNAwashbuffer andwater'),))
        else:c.op('dilute','Dilute actual1.5µlinput to10.5µl',S.GENERIC,(c.material('dilution_water','ActualRNase-free water addition to10.5µl'),),state=start.state)
        rp = g.input(prefix+'rt_primer', '1 µL of 2 µM source SR RT primer', K.OLIGO,
                     state=Construct([Segment('source RT primer', RT_PRIMER)]))
        c.op('rt_anneal', 'INFERRED contact — anneal SR RT primer to the retained adapter-bearing RNA',
             S.HYBRIDIZATION, ((rp, R.STRUCTURAL),
                               c.cond('rt_anneal_conditions', '65 °C for 2 min, then move to ice')),
             state=template_scene(five=True, primer=True))
        c.op('rt', 'Reverse-transcribe the primed RNA with SuperScript IV', S.REVERSE_TRANSCRIPTION,
             ((rp,R.STRUCTURAL),c.cat('ssiv','Actual 1 µl SuperScript IV'),
              c.material('rt_nts','Actual 2 µl 10 mM dNTP'),c.material('rt_dtt','Actual 1 µl 100 mM DTT'),
              c.material('rt_inhibitor','Actual 0.5 µl RNaseOUT'),c.cond('rt_buffer','Actual 4 µl 5× SSIV buffer')),
             state=cdna_scene(), chemical_state={'RNA_site':'Ψ-BS' if prefix=='treated_' else 'Ψ',
                 'RNA_retained':True,'cDNA':'Selected treated adduct can yield a skipped or copied base; unconverted and background classes remain unresolved.'})
        c.op('rnase_h', 'Add RNase H and digest at 37 °C for 20 min', S.DIGESTION,
             (c.cat('rnaseh_enzyme','Actual 1 µl RNase H'),), state=cdna_scene(debris=True),
             chemical_state={'cDNA':'Selected deletion and nondeletion cDNAs remain distinct from RNA chemistry.',
                             'RNA_fragments':'Copresent until physical DNA-column workup'})
        c.op('heat', 'Heat the digestion mixture at 70 °C for 5 min', S.THERMAL_TREATMENT,
             (c.cond('heat_conditions','Actual source 70 °C for 5 min'),),state=c.x.state)
        reference=cdna_scene()
        c.clean('dna_cleanup','DNA cleanup; 20 µl stock stored at −80 °C',
                (c.material('dna_column','Actual DNA Clean and Concentrator materials',K.SELECTION),),
                state=reference)
        selected=g.product(prefix+'pcr_template','Actual 4 µl of20µlcDNAstock for one representative sourcePCR allocation',K.MOLECULAR,state=reference);rest=g.product(prefix+'cdna_stock','Nominal16µluntransferred cDNA stock; actual further PCR count unassigned',K.MOLECULAR,state=selected.state)
        g.react(prefix+'pcr_allocate','Actual 4 µl perPCR allocation from20µlstock; no invented replicate count',S.SPLIT,((c.x,R.TEMPLATE),),(selected,rest));g.mark_terminal(Terminal(rest.id,Disposition.STORED,'Source cDNA stock is stored at −80 °C; further PCR allocations remain unassigned.'));c.x=selected
        sr, indexed = pcr_primers()
        forward = g.input(prefix+'pcr_forward', 'NEBNext SR Primer for Illumina, period reference',
                          K.OLIGO, state=sr)
        reverse = g.input(prefix+'pcr_reverse', 'NEBNext indexed primer, period single-index family',
                          K.OLIGO, state=indexed)
        _, _, library = pcr_products(selected.state, sr, indexed)
        amplified_state = Scene.duplex(list(library), label='INFERRED — gel-bound library class')
        c.op('pcr', 'Amplify the cDNA with SR and indexed primers', S.PCR,
             pcr_supplies(c)+((forward,R.STRUCTURAL),(reverse,R.STRUCTURAL)),
             geometry=StrandPCRGeometry(selected.state,
                 (PCRStrandContact('cdna', forward.id, sr, len(SR_PCR_ARM)),), PCR_SCOPE),
             state=amplified_state)
        c.clean('gel','Actual 3.5% low-melting agarose library purification',
                (c.material('gel_material','Actual sourcegelpurificationmaterials',K.SELECTION),))
        load=g.product(prefix+'loading','Actual selected NovaSeq6000library loading contribution; amount unassigned',
                       K.LIBRARY,state=c.x.state)
        libstock=g.product(prefix+'library_stock','Untransferred prepared library stock; amount/fate unassigned',
                           K.LIBRARY,state=c.x.state)
        g.react(prefix+'loading_allocate','Allocate actual source sequencing contribution',S.SPLIT,((c.x,R.TEMPLATE),),(load,libstock));g.mark_terminal(Terminal(libstock.id,Disposition.UNRESOLVED,'Sourcepreparedlibrary remainder'))
        g.sequence(load, SequencingPlan(library, (READ1,), acquired_roles=('Read 1',),
            read_lengths={'Read 1':100}, read_uses={'Read 1':'extract_then_include'},
            limitation=READOUT_DESCRIPTION))
    g.declare_reviewed_scope(COMMON_SCOPE,SOURCE)
    for prefix in ('input_','treated_'):g.declare_reviewed_scope(tuple(prefix+k for k in BRANCH_SCOPE),SOURCE)
    g.declare_reviewed_scope(tuple('treated_'+k for k in TREATED_SCOPE),SOURCE);g.declare_reviewed_scope(('input_dilute','input_dilute_product','input_dilution_water'),SOURCE)
    return g.require_publishable()

COMMON_SCOPE=tuple("""rna fragment fragment_product fragment_buffer fragment_cleanup fragment_cleanup_kept fragment_cleanup_waste fragment_column end_repair end_repair_product pnk_first pnk_buffer phosphorylate phosphorylate_product pnk_second pnk_atp end_cleanup end_cleanup_kept end_cleanup_waste end_column rna3_adapter rna3_ligation rna3_ligation_product rnl2 rnl2_peg rnl2_inhibitor rnl2_buffer deadenylate deadenylate_product deadenylase recjf_digest recjf_digest_product recjf rna3_cleanup rna3_cleanup_kept rna3_cleanup_waste rna3_column rna5_adapter rna5_ligation rna5_ligation_product rnl1 rnl1_atp rnl1_peg rnl1_buffer rna5_cleanup rna5_cleanup_kept rna5_cleanup_waste rna5_column source_split input_rna treated_rna""".split())
BRANCH_SCOPE=tuple("""rt_primer rt_anneal rt_anneal_product rt_anneal_conditions ssiv rt_nts rt_dtt rt_inhibitor rt_buffer rt rt_product rnase_h rnase_h_product rnaseh_enzyme heat heat_product heat_conditions dna_cleanup dna_cleanup_kept dna_cleanup_waste dna_column pcr_allocate pcr_template cdna_stock pcr_forward pcr_reverse pcr_supplies pcr_supplies_inventory pcr_supplies_enzyme pcr_supplies_nts pcr_supplies_buffer pcr pcr_product gel gel_kept gel_waste gel_material loading_allocate loading library_stock""".split())
TREATED_SCOPE=tuple("""bisulfite bisulfite_product bs_reagent bs_conditions bs_capture bs_capture_kept bs_capture_waste bs_binding desulfonate desulfonate_product desulfonation_reagent desulfonation_condition bs_cleanup bs_cleanup_kept bs_cleanup_waste bs_wash""".split())

def treated_walkthrough(graph):
    states = graph.materials
    start = states['end_cleanup_kept']
    workflow = Workflow(MolecularState('INFERRED — end-repaired RNA',
                                       tuple(start.state.rows())), track_graph=False)
    for action, key in (
        ('Ligate the 3′ adapter with its inline barcode', 'rna3_ligation_product'),
        ('Ligate the 5′ adapter with its separate random window', 'rna5_ligation_product'),
        ('Divide the adapted RNA and treat one portion with bisulfite', 'treated_bs_cleanup_kept'),
        ('Copy the treated RNA and recover cDNA', 'treated_dna_cleanup_kept'),
    ):
        workflow.react(action, states[key].state.rows(), name=action)
    return workflow


def render_page():
    g = protocol_graph()
    first, reciprocal, _ = pcr_products(g.materials['treated_pcr_template'].state, *pcr_primers())
    pcr = Workflow(MolecularState('First-strand cDNA', tuple(first.rows())), track_graph=False)
    pcr.react('The SR primer extends and adds P5', reciprocal.rows(),
              name='Indexed primer on the RNA-sense copy')
    pcr.react('The indexed primer adds P7 and the sample index', g.materials['treated_pcr_product'].state.rows(),
              name='Amplified duplex')
    pcr.react('Agarose selection recovers the retained duplex', g.materials['treated_gel_kept'].state.rows(),
              name='Gel-purified library')
    return assemble_page(g, (
        head('BID-seq — RNA adduct and DNA readout'),
        '<main class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true"><h1>BID-seq</h1>'
        '<p>Bisulfite creates a pseudouridine adduct in RNA. When SSIV copies that RNA, '
        'it can skip the complementary base, producing a deletion signal in the cDNA.</p>'
        '<p><a href="https://doi.org/10.1038/s41587-022-01505-w">Dai et al. (2022)</a> · '
        '<a href="01_bid_seq.html">Research note</a> · <a href="#sequencing-readout">Readout</a></p>',
        '<h2>Adapter ligation and reverse transcription</h2>',
        '<p>The adapted RNA splits into treated and untreated portions. The diagram follows the '
        'treated portion. The input aliquot goes directly to reverse transcription with the same '
        'SR RT primer. The input and treated cDNAs enter separate PCR and gel purifications.</p>',
        workflow_panel(treated_walkthrough(g)),
        '<h2>Indexed amplification and library selection</h2>',
        '<p>The same primer geometry applies to both libraries. The SR primer first pairs with '
        'the RNA5-derived part of the cDNA. The indexed primer pairs with the newly copied '
        '3′ adapter site. Later rounds copy the full terminal arms on both strands.</p>',
        workflow_panel(pcr),
        SequencingReadout('treated_loading',
            note='Inferred single-index DNA for the two distinct libraries; reverse transcription determines '
                 'whether the treated insert carries a deletion. The Read 1 arrow shows a compatible entry footprint.',
            caption='Gel-purified DNA with P5 and P7 ends, shown in RNA-sense orientation',
            reads=(SourceRead('Read 1', 100,
                'Begins in the 5′ random window and continues into the insert. If enough cycles remain, '
                'it can reach the 3′ random window and ATCACG.', 'extract_then_include'),),
            after_html=info('The defining study prints ATCACG in the 3′ adapter for both branches. '
                'The adapter order in step 11 of the '
                '<a href="https://doi.org/10.1038/s41596-023-00917-5">later BID-seq procedure</a> '
                'omits that interval. The diagram uses the defining study order.')),
        '<details><summary>Conditional deletion example and activated adapter</summary>',
        panel(readout_example().rows(), caption='INFERRED — a source model RNA context and two possible cDNA products.'),
        panel(adapter3_scene().rows(), caption='Source activated 3′ adapter with its N5 window, inline '
              'barcode and non-nucleotide C3 block.'),
        '</details>',
        '<details><summary>Full preparation and separate material outcomes</summary>',
        WorkflowSection('Shared preparation and distinct input and treated outputs'), '</details></main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();p=SitePath('AGUGA',2).treat().copy(skip=True)
    c('RNA adduct survives a selected cDNA deletion',(p.rna,p.adduct,p.first_strand,p.rna_retained),('AGUGA',True,'TCCT',True))
    c('same adduct permits a nondeletion path',SitePath('AGUGA',2).treat().copy(skip=False).first_strand,'TCACT')
    try:SitePath('AGUGA',2).copy(skip=True);bad=False
    except ValueError:bad=True
    c('specific adduct-deletion relation cannot silently describe untreated RNA',bad,True)
    c('opposite-end identifiers retain distinct identities',len({s.feature.id for s in [*adapter3(),*adapter5()] if s.feature}),3)
    original=Source(sources_root()/'bid-seq__10.1038+s41587-022-01505-w'/'s41587-022-01505-w_PMC10017504.xml.txt','published Methods233–237')
    if have(c,original,label='source library oligos'):
        text=''.join(original.path.read_text().split())
        c('RT primer source transcription',RT_PRIMER in text,True)
        c('3′adapter activation and non-nucleotide block preserved','5′App-NNNNNATCACG'+il.TRIM_SEEN_IN_READ1[:21]+'-3SpC3' in text,True)
        c('5′RNA adapter random barcode source',(il.TRUSEQ_SMALL_RNA_RA5+'NNNNN').replace('T','U') in text,True)
    g=protocol_graph()
    c('Actual common preparedRNA split',tuple(g.steps['source_split'].outputs),('input_rna','treated_rna'))
    c('Distinct freshPNK dose provenance',g.materials['pnk_first'].id!=g.materials['pnk_second'].id,True)
    c('Treated bisulfite is a molecular reactant',g.materials['treated_bs_reagent'].kind,K.MOLECULAR)
    c('Input branch avoids bisulfite','input_bisulfite' in g.steps,False)
    c('Actual production template allocations',tuple(g.steps[k+'pcr'].inputs[0].material for k in ('input_','treated_')),('input_pcr_template','treated_pcr_template'))
    c("Both nominal cDNA remainders retain the source storage disposition",
      tuple(g.terminals[k + "cdna_stock"].disposition for k in ("input_", "treated_")),
      (Disposition.STORED, Disposition.STORED))
    c('Two actual DNA-library outputs',len(g.sequencing),2)
    for terminal, plan in g.sequencing.items():
        library = plan.library
        c(f'{terminal} P5 and P7 ends', (library.top()[:len(il.P5)], library.top()[-len(il.P7):]),
          (il.P5, il.P7_RC))
        c(f'{terminal} retains all separate adapter and PCR identifiers',
          {part.feature.id for part in library if part.feature},
          {'bid_random_5', 'bid_random_3', 'bid_inline', 'bid_pcr_index'})
        landing = sp.locate(library, READ1)
        c(f'{terminal} opens Read 1 at the RNA5 random window',
          (landing.strand, landing.reads_from), ('bottom', '5′ random window'))
    c('Normal publication gate',g.publication_problems(),[])
    c.report(exit_on_fail=True)
if __name__=='__main__':selftest()
