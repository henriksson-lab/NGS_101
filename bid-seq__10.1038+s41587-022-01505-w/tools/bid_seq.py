"""BID-seq selected RNA-adduct/cDNA-deletion path, not a deletion-rate predictor."""
from dataclasses import dataclass,replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct,Segment,Scene,feature,revcomp,panel,complement_segments,MolecularState,Workflow,workflow_panel
from protocol_model import role
import illumina as il
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PrimerExtension
from protocol_views import assemble_page,WorkflowSection
from page import head,info
PAGE_FILE="bid-seq.html"
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan
SOURCE='Dai et al.DOI10.1038/s41587-022-01505-w; published PMC10017504 Methods233–237, Results87–103 and analysis281'
RT_PRIMER=il.TRIM_SEEN_IN_READ1[:21]
RT_PRIMER=revcomp(RT_PRIMER)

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


def sr_pcr_reference(template):
    strand = Construct(template.strands['cdna'].segs, name='Selected source-ended BID cDNA')
    primer = Construct((Segment('NEB SR primer reference',
        'AATGATACGGCGACCACCGAGATCTACACGTTTCAGAGTTCTACAGTCCGA',
        inferred=True, note='The vendor oligo table marks a terminal phosphorothioate bond.'),))
    return PrimerExtension(strand, primer, 20,
                           'The common SR primer reference contacts the copied source RNA5 body '
                           'beside the random window. Sample index and whole occupancy remain open.')


def readout_example():
    """Source model five-mer context, not an actual whole library or rate model."""
    treated=SitePath('AGUGA',2).treat()
    sc=Scene();sc.strand('rna',[Segment('model AG',treated.rna[:2]),Segment('designated Psi','U',note='Ψ-BS in treated example; RNA backbone retained'),Segment('model GA',treated.rna[3:])],label='Source model AGΨGA context')
    sc.mark('rna','designated Psi','Ψ-BS remains in RNA')
    sc.strand('skip',[Segment('selected deletion copy',treated.copy(skip=True).first_strand,inferred=True)],label='INFERRED — one possible cDNA deletion product')
    sc.strand('nondelete',[Segment('selected nondeletion copy',treated.copy(skip=False).first_strand,inferred=True)],label='INFERRED — alternative nondeletion product')
    return sc


def library_class():
    sc=Scene();sc.strand('library',[role('whole SR/NEBNext PCR endpoints and index unassembled',inferred=True)],label='Source library class; core shown above')
    return sc


def walkthrough(graph):
    initial=Scene();initial.strand('rna',[role('polyA-selected biological RNA')],label='Source10–20ng RNA')
    w=Workflow(MolecularState('0 · Shared biological RNA preparation',tuple(initial.rows())),track_graph=False)
    def add(action,sc,name,note):w.react(action,sc.rows(),name=name,note=note)
    end=Scene();end.strand('rna',[role('fragmented RNA',inferred=True)],mod5='P',mod3='OH',label='INFERRED — intended repaired end class')
    add('1 · Fragment RNA and repair both ends',end,
        'INFERRED — intended5′phosphate/3′OH substrate class',
        '10–20ng polyA+RNA, fragmentation70°C14min, RNA-column cleanup. First3µl PNK in30µl37°C45min; then a fresh1.5µl PNK plus1.5µl10mM ATP37°C45min. These are two actual enzyme additions, not one duplicated inventory description. Purify to10µl. Whole end distributions and repair yields remain unassigned.')
    add('2 · Ligate preadenylated DNA adapter to RNA3′OH',template_scene(),
        'INFERRED — conditional RNA–DNA3-adapter template class',
        'Source DNA donor is5′App–N5–ATCACG–adapterbody–3′SpC3. Anneal70°C2min/ice, add truncatedKQ RNA ligase2/PEG/RNase inhibitor;25°C2h then16°C10h. Activation AMP is released in productive ligation, not retained as a base. The3′C3 spacer is a non-nucleotide blocker. ATCACG is source inline code; randomN5 is a distinct source window whose molecule-UMI meaning is not assumed.')
    add('3 · Destroy excess free adapters, then physically recover RNA',template_scene(),
        'INFERRED — retained RNA-adapter class; selectivity unquantified',
        'Dilute to47µl,5′deadenylase2µl30°C30min thenRecJf1µl37°C30min. These are chemical/exonuclease changes before physical RNA-column separation. Cleanup is not a guarantee that all unwanted oligos/products disappear. Elute9.3µl; sourceRNA3 covalent junction and biological sequence remain unassembled outside this expected class.')
    add('4a · Present the RNA5 ligating ends', graph.steps['rna5_ligation'].geometry,
        'INFERRED — representative adapter 3′ hydroxyl and RNA 5′ phosphate',
        'The source gives the adapter sequence and 5′ phosphorylation of the RNA input. '
        'The termini shown describe the productive class.')
    add('4b · Ligate the separate RNA5 adapter',graph.materials['rna5_ligation_product'].state,
        'INFERRED — two-adapter reference with distinct random windows',
        'Source RNA5 body–N5 joins its3′end to repaired RNA5′P. Anneal70°C2min/ice, RNA ligase1 withATP/PEG at25°C8h, then RNA-column cleanup to10µl. Do not infer a free adapter terminal phosphate from its name. The two N5 windows retain different identities; neither replaces the fixedATCACG inline code.')
    add('5 · Split the same10µl prepared RNA into input and treated branches',graph.materials['input_rna'].state,
        'INFERRED — same template class distributed into distinct aliquots',
        'Save1.5µl as input and treat8.5µl. Input is diluted to10.5µl; only treated receives45µl fresh2.4MNa2SO3/0.36MNaHSO3 reagent,70°C3h, column binding/wash,200µl desulfonation buffer1h at room temperature, two washes and10.5µl elution. This is actual sample allocation, not two independent biological preparations or a later physical pool.')
    add('6 · Anneal source SR RT primer after treatment/control processing',
        graph.materials['treated_rt_anneal_product'].state,
        'INFERRED — exact source primer foot on the intact-adapter reference',
        'Both10.5µl branches receive1µl2µM SR RT primer,65°C2min/ice. Primer sequenceAGACGTGTGCTCTTCCGATCT pairs the source3′adapter DNA body; random3-window and inlineATCACG are copied after that primer start. The non-nucleotideC3 blocker is not copied as a base. Adduct chemistry acts on RNA and is distinct from DNA readout.')
    add('7 · SSIV copies RNA; Ψ-BS can yield a cDNA deletion',readout_example(),
        'INFERRED — source model5mer mechanism, not the biological library sequence',
        'SSIV50°C1h with source dNTP/DTT/RNaseOUT/buffer. In the modelAGΨGA context, treatedΨ-BS can be copied with a skipped complementary base or without deletion. RNA still contains the residue in both paths. No motif-independent rate, complete conversion or deletion for every adduct is imposed. This model sequence illustrates the copying distinction; its separate small-oligo assay incubation is not substituted for the biological3h treatment.')
    add('8 · RNaseH degrades templates; recover cDNA physically',
        graph.materials['treated_dna_cleanup_kept'].state,
        'INFERRED — adapter-derived cDNA core with biological interval unassigned',
        'Add1µl RNaseH,37°C20min, then70°C5min. RNA cleavage products remain in the reaction until DNA Clean and Concentrator separates material. Elute20µl cDNA stock, stored−80°C. The expected copied adapter core preserves both random-window identities and inline barcode; actual RNA deletion/nondeletion sequences and end chemistry remain unassembled.')
    add('9 · Allocate source PCR contribution and add indexes',library_class(),
        'Source full PCR/index polymers and occupied product geometry unassembled',
        'Use4µl of each20µl cDNA stock in one representative15cycle PCR withSR Primer forIllumina and NEBNext indexed primer;16µl nominal stock remains outside that allocation. Exact historical primer bodies/index members remain unassembled, so no current-kit order is invented. Additional PCR count is unassigned.')
    add('10 · Gel-purify and sequence the two source library branches',library_class(),
        'Source loading contributions; no invented control pool or QC allocation',
        '3.5%low-melting agarose purification, then selected NovaSeq6000 single-end100bp loading contributions. Whole final index mask and read footprint remain unassembled. Input/treated comparison, deduplication and mutation calling operate on data; they do not physically delete RNA residues or remove every nondeletion molecule. AdjacentU contexts can leave deletion-position ambiguity.')
    return w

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

READOUT_DESCRIPTION = 'The source acquired NovaSeq 6000 SE100 and trimmed five-base random barcodes from read ends after deduplication. Processed reads shorter than 20 nt were discarded, and the aligned reads were split by reference strand. The treated readout uses deletion calls, while the input supports ordinary gene-abundance analysis. Whole primer landing, index acquisition and study index members remain unresolved.'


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
        forward=g.input(prefix+'pcr_forward','Actual sourceSR Primerfor Illumina functionalclass; whole historical orderunassembled',K.OLIGO);reverse=g.input(prefix+'pcr_reverse','Actual sourceNEBNextindexedprimer functional class; whole body/member unassembled',K.OLIGO,chemical_state={'sample_index':'Sourceindexedprimerclass, exactvalue/width/coordinate unassigned'})
        copied_parts = [
            Segment('Copied native interval; length unassigned', 'XXXX', placeholder=True)
            if part.top.startswith('[') else part
            for part in selected.state.strands['cdna'].segs
        ]
        amplified_state = Scene.duplex(
            (Segment('Unassigned outer PCR arm', 'XXXX', placeholder=True),
             *copied_parts,
             Segment('Unassigned opposite PCR arm', 'XXXX', placeholder=True)),
            label='INFERRED — regional duplex from a complete copy of the selected cDNA')
        amplified_state.note('top', 'The copied region includes the source-ended cDNA. '
                             'Historical PCR primer bodies and occupancy remain open.')
        c.op('pcr','Actual 15-cycle production PCR',S.PCR,
             pcr_supplies(c)+((forward,R.STRUCTURAL),(reverse,R.STRUCTURAL)),
             geometry=PCRGeometry.unavailable(selected.state,reason='The retained 4 µL cDNA aliquot has a conditional SR primer contact '
                 'with the E7300 v5.0 order, p. 18. '
                 'The Methods name the NEB SR primer and a NEBNext index family but do not '
                 'give the historical primer bodies or selected index. The opposite site belongs '
                 'to a reciprocal DNA copy and complete products remain open.'),
             state=amplified_state)
        c.clean('gel','Actual 3.5% low-melting agarose library purification',
                (c.material('gel_material','Actual sourcegelpurificationmaterials',K.SELECTION),))
        load=g.product(prefix+'loading','Actual selected NovaSeq6000library loading contribution; amount unassigned',
                       K.LIBRARY,state=c.x.state)
        libstock=g.product(prefix+'library_stock','Untransferred prepared library stock; amount/fate unassigned',
                           K.LIBRARY,state=c.x.state)
        g.react(prefix+'loading_allocate','Allocate actual source sequencing contribution',S.SPLIT,((c.x,R.TEMPLATE),),(load,libstock));g.mark_terminal(Terminal(libstock.id,Disposition.UNRESOLVED,'Sourcepreparedlibrary remainder'))
        g.sequence(load,SequencingPlan(acquired_roles=('Read 1',),read_lengths={'Read 1':100},
            read_uses={'Read 1':'include'}, limitation=READOUT_DESCRIPTION))
    g.declare_reviewed_scope(COMMON_SCOPE,SOURCE)
    for prefix in ('input_','treated_'):g.declare_reviewed_scope(tuple(prefix+k for k in BRANCH_SCOPE),SOURCE)
    g.declare_reviewed_scope(tuple('treated_'+k for k in TREATED_SCOPE),SOURCE);g.declare_reviewed_scope(('input_dilute','input_dilute_product','input_dilution_water'),SOURCE)
    return g.require_publishable()

COMMON_SCOPE=tuple("""rna fragment fragment_product fragment_buffer fragment_cleanup fragment_cleanup_kept fragment_cleanup_waste fragment_column end_repair end_repair_product pnk_first pnk_buffer phosphorylate phosphorylate_product pnk_second pnk_atp end_cleanup end_cleanup_kept end_cleanup_waste end_column rna3_adapter rna3_ligation rna3_ligation_product rnl2 rnl2_peg rnl2_inhibitor rnl2_buffer deadenylate deadenylate_product deadenylase recjf_digest recjf_digest_product recjf rna3_cleanup rna3_cleanup_kept rna3_cleanup_waste rna3_column rna5_adapter rna5_ligation rna5_ligation_product rnl1 rnl1_atp rnl1_peg rnl1_buffer rna5_cleanup rna5_cleanup_kept rna5_cleanup_waste rna5_column source_split input_rna treated_rna""".split())
BRANCH_SCOPE=tuple("""rt_primer rt_anneal rt_anneal_product rt_anneal_conditions ssiv rt_nts rt_dtt rt_inhibitor rt_buffer rt rt_product rnase_h rnase_h_product rnaseh_enzyme heat heat_product heat_conditions dna_cleanup dna_cleanup_kept dna_cleanup_waste dna_column pcr_allocate pcr_template cdna_stock pcr_forward pcr_reverse pcr_supplies pcr_supplies_inventory pcr_supplies_enzyme pcr_supplies_nts pcr_supplies_buffer pcr pcr_product gel gel_kept gel_waste gel_material loading_allocate loading library_stock""".split())
TREATED_SCOPE=tuple("""bisulfite bisulfite_product bs_reagent bs_conditions bs_capture bs_capture_kept bs_capture_waste bs_binding desulfonate desulfonate_product desulfonation_reagent desulfonation_condition bs_cleanup bs_cleanup_kept bs_cleanup_waste bs_wash""".split())

def render_page():
    g=protocol_graph();sc=Scene();sc.strand('RNA5',list(adapter5()),label='Free source RNA5 adapter; terminal modifications not assigned from its name')
    contact = sr_pcr_reference(g.materials['treated_pcr_template'].state)
    return assemble_page(g,(head('BID-seq — RNA adduct and DNA readout'),'<main class="wrap" data-protocol-complete="true"><h1>BID-seq</h1><p>Optimized bisulfite chemistry creates a pseudouridine–bisulfite RNA adduct. SSIV can omit a complementary base while copying that adduct; the RNA residue is not deleted. Shared adapter-ligated RNA is physically divided into input and treated library branches.</p><p><a href="https://doi.org/10.1038/s41587-022-01505-w">Dai et al. (2022)</a> · <a href="01_bid_seq.html">Research note</a></p>',info('Published defining-source preparation, not a successor protocol. INFERRED — source-intended acceptor/end classes and selected adduct/deletion paths do not determine whole transcript sequences, conversion rates or exact occupied library molecules. Unknown historical primer bodies, full landing and index cycles remain unassembled.'),'<h2>Preparation, molecule by molecule</h2>',workflow_panel(walkthrough(g)),
        '<h2>Known free adapter stocks</h2>'
        '<p>The defining study prints the ATCACG inline barcode in its 3′ adapter. '
        'Step 11 of the <a href="https://doi.org/10.1038/s41596-023-00917-5">'
        'later BID-seq procedure</a> prints an adapter order with the same N5 and common '
        'adapter body, with no ATCACG interval. The study schematic retains the inline '
        'barcode in both the input and treated branches.</p>',panel(adapter3_scene().rows(),caption='Source activated DNA3 adapter with non-nucleotide C3 block; N5 random window and printed ATCACG inline barcode do not establish a whole final library.'),panel(sc.rows(),caption='Source RNA5 adapter with a distinct N5 window; molecule-UMI interpretation remains unassigned.'),'<p>The local contact uses the <a href="https://s3.amazonaws.com/pr-journal/77pfw26.pdf">NEB E7300 v5.0 SR primer order, p. 18</a>, as a reagent-family reference.</p>',panel(contact.rows(),caption='INFERRED — common NEB SR PCR primer contact on the retained first strand'),'<h2>Allocations and read setup</h2><p>The actual 10 µl prepared RNA stock splits into 1.5 µl input and 8.5 µl treated. Both routes reach 10.5 µl before RT. Each 20 µl cDNA stock contributes 4 µl to a representative 15-cycle PCR allocation, leaving 16 µl nominal cDNA stock at −80 °C; additional PCR count is unassigned. Gel-purified libraries use NovaSeq6000 SE100. No extra QC aliquot or physical pool between controls is invented.</p>',info(READOUT_DESCRIPTION),'<details><summary>Full source preparation, both libraries and physical fates</summary>',WorkflowSection('Shared preparation and distinct input/treated outputs'),'</details></main>'))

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
    c('Normal publication gate',g.publication_problems(),[])
    c.report(exit_on_fail=True)
if __name__=='__main__':selftest()
